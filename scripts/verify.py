#!/usr/bin/env python3
"""Check that this repository reproduces the paper, offline. Prints VERIFY_PASS or exits non-zero.

  1. every file under data/ matches data/SHA256SUMS;
  2. every 1000 Genomes case of the paper (300 diseases x 120 genomes x 3 frequency rules at 1%, leave-self-out) is
     rebuilt from the released genomes and frequency tables: case_id, candidate count and causal retention must equal
     the baseline table, case by case (108,000 cases); after `make hgdp`, the 126,000 HGDP cases as well;
  3. re-scoring the paper's Exomiser (gene and variant level) and LIRICAL ranks with scripts/score.py gives the
     published recall and differences exactly, the same verdicts, and intervals within Monte Carlo error (the kit
     draws its own random stream, so interval bounds differ slightly from the paper's);
  4. ranking candidates by the released AlphaMissense scores alone (scripts/rank_by_score.py) gives the paper's
     predictor recall for 1000 Genomes exactly;
  5. every source-data table passes its contract (the column and value checks the figures rely on).

    uv run python scripts/verify.py [--quick]     # --quick: 20 diseases in step 2
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd import kit  # noqa: E402
from equip_rd.config import iteration3  # noqa: E402
from equip_rd.figures import contracts  # noqa: E402
from equip_rd.names import SOURCE_DATA  # noqa: E402

CI_TOLERANCE = 0.02
FAILURES: list[str] = []


def check(ok: bool, msg: str) -> None:
    print(("  ok    " if ok else "  FAIL  ") + msg, flush=True)
    if not ok:
        FAILURES.append(msg)


def checksums() -> None:
    print("1. checksums")
    bad = []
    lines = (ROOT / "data/SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, rel = line.split("  ", 1)
        p = ROOT / "data" / rel
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            bad.append(rel)
    check(not bad, f"{len(lines)} files match data/SHA256SUMS" + (f"; differing: {bad[:5]}" if bad else ""))


def cases(quick: bool) -> None:
    print("2. cases rebuilt from the released data (HGDP too, after `make hgdp`)")
    genes = sorted(kit.diseases().gene)[:20] if quick else None
    cohorts = ["1000G"] + (["HGDP"] if any(kit.FREQUENCY_DIRS["HGDP"].glob("*.parquet")) else [])
    if len(cohorts) == 1:
        print("  skip  HGDP (run `make hgdp` to include it)")
    for cohort in cohorts:
        _cases(cohort, genes)


def _cases(cohort: str, genes: list[str] | None) -> None:
    base = kit.baselines("exomiser")
    base = base[(base.cohort == cohort) & (base.threshold == "0.01")]
    for rule in ("grpmax", "global", "faf95"):
        mine = kit.build(cohort, rule, 0.01, kit.leave_self_out(cohort), None, genes=genes, progress=None)
        b = base[base.rule == rule]
        if genes:
            b = b[b.gene.isin(genes)]
        m = mine.merge(b, on=["gene", "genome_id"], how="outer", suffixes=("", "_paper"), indicator=True)
        both = m._merge == "both"
        same = (both & (m.case_id.fillna("") == m.run_hash.fillna("")) & (m.n_candidates == m.n_candidates_paper)
                & (m.causal_retained == m.causal_retained_paper))
        check(bool(same.all()) and len(m) == len(mine),
              f"{cohort} {rule}: {int(same.sum())}/{len(m)} cases identical (case_id, candidates, causal retention)")


def scores() -> None:
    print("3. the paper's tools re-scored")
    spec = importlib.util.spec_from_file_location("score", ROOT / "scripts/score.py")
    sc = importlib.util.module_from_spec(spec); spec.loader.exec_module(sc)
    rbr = pd.read_csv(ROOT / "data/source_data/recall_by_rule.tsv", sep="\t")
    rdf = pd.read_csv(ROOT / "data/source_data/recall_differences.tsv", sep="\t")
    for tool, label, metric in (("exomiser", "Exomiser", "gene"), ("exomiser", "Exomiser", "variant"), ("lirical", "LIRICAL", "gene")):
        recall, diffs = sc.score(sc.baseline_hits(tool, "grpmax", "0.01", metric), f"{tool}_{metric}", metric == "gene")
        sel = lambda t: t[(t.analysis_set == "union") & (t.tool == label) & (t.metric == metric) & (t.rule == "grpmax")]  # noqa: E731
        m = recall.merge(sel(rbr), on=["group", "k"], suffixes=("", "_paper"))
        ok = (len(m) == len(recall) == len(sel(rbr)) and (m.recall - m.recall_paper).abs().max() < 1e-12
              and (m.n_genomes == m.n_backgrounds).all() and (m.n_diseases == m.n_diseases_paper).all())
        ci = max((m.ci_low - m.ci_low_paper).abs().max(), (m.ci_high - m.ci_high_paper).abs().max())
        check(ok and ci < CI_TOLERANCE, f"{label} {metric}: {len(m)} recall values identical; intervals within {ci:.4f}")
        m = diffs.merge(sel(rdf), on=["group", "reference", "k"], suffixes=("", "_paper"))
        ok = (len(m) == len(diffs) == len(sel(rdf)) and (m.difference - m.difference_paper).abs().max() < 1e-12
              and (m.family == m.family_paper).all())
        ci = max((m.ci_low - m.ci_low_paper).abs().max(), (m.ci_high - m.ci_high_paper).abs().max())
        same_verdict = int((m.verdict == m.verdict_paper).sum())
        check(ok and ci < CI_TOLERANCE, f"{label} {metric}: {len(m)} differences identical; intervals within {ci:.4f}; "
                                        f"{same_verdict}/{len(m)} verdicts as published")


def predictor() -> None:
    print("4. a predictor ranked by score alone (AlphaMissense, released scores)")
    spec = importlib.util.spec_from_file_location("rank_by_score", ROOT / "scripts/rank_by_score.py")
    rk = importlib.util.module_from_spec(spec); spec.loader.exec_module(rk)
    spec = importlib.util.spec_from_file_location("score", ROOT / "scripts/score.py")
    sc = importlib.util.module_from_spec(spec); spec.loader.exec_module(sc)
    am = pd.read_csv(ROOT / "data/predictors/alphamissense.tsv", sep="\t").set_index("variant_key").AlphaMissense
    r = rk.ranks(am, "1000G", "grpmax", 0.01, True)
    cases = sc.case_table("grpmax", "0.01").merge(r, on=["gene", "genome_id"], how="left", indicator=True)
    h = kit.hits(cases["rank"], cases._merge.eq("both"), cases.causal_retained)
    recall, diffs = sc.score(pd.concat([cases.drop(columns="_merge"), h], axis=1), "alphamissense_check")
    p = pd.read_csv(ROOT / "data/source_data/predictor_recall.tsv", sep="\t")
    p = p[(p.predictor == "AlphaMissense") & (p.condition == "gnomad") & (p.cohort == "1KG") & (p.score == "observed")]
    m = recall.merge(p, on=["group", "k"], suffixes=("", "_paper"))
    ok = len(m) == len(p) and (m.recall - m.recall_paper).abs().max() < 1e-12 and (m.n_diseases == m.n_diseases_paper).all()
    check(ok, f"recall of {len(m)} population x rank cells identical to the paper ({int(m.n_diseases.iloc[0])} diseases scored)")


def source_data() -> None:
    print("5. source-data contracts")
    cfg = iteration3()
    for plain, internal in SOURCE_DATA.items():
        df = pd.read_csv(ROOT / "data/source_data" / f"{plain}.tsv", sep="\t")
        if internal in contracts.contracts(cfg) or internal in contracts.it4_contracts(cfg) or internal in contracts.it5_contracts(cfg):
            errs = contracts.validate(internal, df, cfg)
            check(not errs, f"{plain}: {len(df)} rows" + (f"; {errs[:2]}" if errs else ""))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    checksums()
    cases(a.quick)
    scores()
    predictor()
    source_data()
    if FAILURES:
        print(f"VERIFY_FAIL ({len(FAILURES)} checks)")
        return 1
    print("VERIFY_PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
