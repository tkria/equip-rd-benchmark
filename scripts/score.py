#!/usr/bin/env python3
"""Score a method's ranks: recall by population and the difference from each comparison group, as in the paper.

Input: a TSV with one row per case and the rank your method gave the causal gene.
  case_id, rank                       (case_id from the cases.tsv written by scripts/build_cases.py), or
  gene, genome_id, rank               (with --rule and --threshold naming the condition the cases were built under)
A rank that is empty, 0 or missing means the causal gene was not returned (a miss). A case whose causal allele the
frequency filter removed is a miss whatever the input says. A case with a kept causal allele that is absent from the
input was not run: it is left out, never counted as a miss, and reported.

Output (--out): recall.tsv (recall at ranks 1, 5, 10 per population with 95% bootstrap intervals) and differences.tsv
(group minus comparison group at ranks 1 and 5 with interval, minimum detectable difference, bootstrap p, Holm-adjusted
p for the primary family and the verdict). Definitions, margin, replicates and seed come from configs/poc.yaml, the
pre-registered parameters of the paper:
  1000 Genomes: each population minus CEU.  HGDP: each group absent from gnomAD minus its declared reference group(s)
  and minus the pooled controls.  Equivalent when the whole interval lies within +/- the margin (0.10); otherwise
  lower/higher when the interval excludes zero, else not resolved.  Primary family (Holm): the groups without reference data at rank 1
  against the declared reference.

    uv run python scripts/score.py --results my_ranks.tsv --name MyTool --out results/mytool
    uv run python scripts/score.py --baseline exomiser --out results/exomiser      # the paper's Exomiser, re-scored
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from equip_rd import bootstrap as bs  # noqa: E402
from equip_rd import kit  # noqa: E402
from equip_rd.config import iteration3, iteration4  # noqa: E402


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, (len(p) - i) * p[j])
        adj[j] = min(1.0, running)
    return adj


def p_boot(boots: np.ndarray) -> float:
    b = boots[~np.isnan(boots)]
    return float(min(1.0, max(2 * min((b <= 0).mean(), (b >= 0).mean()), 1 / len(b))))


def verdict(lo: float, hi: float, margin: float) -> str:
    if lo > -margin and hi < margin:
        return "equivalent"
    if hi < 0:
        return "lower"
    if lo > 0:
        return "higher"
    return "not_resolved"


def case_table(rule: str, threshold: str) -> pd.DataFrame:
    """Every disease x genome under one condition, with case_id and causal retention (from the Exomiser baseline,
    which covers every case; HGDP needs no rebuild for scoring)."""
    b = kit.baselines("exomiser")
    b = b[(b.rule == rule) & (b.threshold == threshold)]
    if b.empty:
        raise SystemExit(f"no cases under rule={rule} threshold={threshold}; build them with scripts/build_cases.py "
                         "and score with case_id")
    return b[["gene", "genome_id", "population", "cohort", "rule", "run_hash", "causal_retained"]].rename(
        columns={"run_hash": "case_id"})


def load_results(path: Path, rule: str, threshold: str, cases_tsv: Path | None) -> pd.DataFrame:
    r = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "rank" not in r:
        raise SystemExit("results need a 'rank' column")
    if cases_tsv is not None:
        cases = pd.read_csv(cases_tsv, sep="\t", dtype=str, keep_default_na=False)
        cases["causal_retained"] = cases.causal_retained.astype(int)
    else:
        cases = case_table(rule, threshold)
    if "case_id" in r:
        if r.case_id.duplicated().any():
            raise SystemExit("duplicate case_id in results")
        d = cases.merge(r[["case_id", "rank"]], on="case_id", how="left", indicator=True)
        d.loc[d.case_id == "", "_merge"] = "left_only"
    elif {"gene", "genome_id"} <= set(r):
        if r.duplicated(["gene", "genome_id"]).any():
            raise SystemExit("duplicate gene x genome_id in results")
        d = cases.merge(r[["gene", "genome_id", "rank"]], on=["gene", "genome_id"], how="left", indicator=True)
    else:
        raise SystemExit("results need case_id, or gene and genome_id")
    unknown = len(r) - int((d._merge == "both").sum())
    if unknown:
        print(f"warning: {unknown} result rows match no case of this condition", file=sys.stderr)
    ranked = (d._merge == "both").to_numpy()
    h = kit.hits(d["rank"].replace("", np.nan), pd.Series(ranked, index=d.index), d.causal_retained)
    d = pd.concat([d.drop(columns=["_merge"]), h], axis=1)
    missing = int(((~ranked) & (d.causal_retained == 1)).sum())
    if missing:
        print(f"note: {missing} cases with a kept causal allele have no result; left out (not counted as misses)",
              file=sys.stderr)
    return d


def baseline_hits(tool: str, rule: str, threshold: str, metric: str = "gene") -> pd.DataFrame:
    b = kit.baselines(tool)
    b = b[(b.rule == rule) & (b.threshold == threshold)].copy()
    col = "variant_rank" if metric == "variant" else "gene_rank"
    return pd.concat([b, kit.hits(b[col], b.ranked, b.causal_retained)], axis=1)


def score(d: pd.DataFrame, name: str, primary_family: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """primary_family=False for variant-level ranks: the paper's primary family is gene-level only."""
    cfg3, cfg4 = iteration3(), iteration4()
    reps, seed = int(cfg4["bootstrap"]["replicates"]), int(cfg4["bootstrap"]["seed"])
    alpha, power = float(cfg4["power"]["alpha"]), float(cfg4["power"]["power"])
    margin = float(cfg3["deeprare_scaleup"]["equivalence_margin_recall_at_1"])
    absent, ctrl = list(cfg3["out_of_reference_groups"]), list(cfg3["same_callset_controls"])
    added = list(cfg4["out_of_reference_groups_added"])
    declared = {g: list(v) for g, v in cfg4["fig4_reference"].items()}
    rng_recall, rng_diff = bs.stream(f"score_recall_{name}", seed), bs.stream(f"score_differences_{name}", seed)
    d = d.dropna(subset=["hit_1"])
    genes = sorted(d.gene.unique())
    recall, diffs = [], []
    for cohort, c in d.groupby("cohort"):
        for g, cg in c.groupby("population"):
            for k in kit.KS:
                h = kit.hit_matrix(cg, k, genes)
                m, lo, hi = bs.crossed_mean(h, reps, rng_recall)
                recall.append(dict(method=name, cohort=cohort, group=g, k=k, n_genomes=h.shape[0],
                                   n_diseases=int((~np.isnan(h)).any(axis=0).sum()), recall=m, ci_low=lo, ci_high=hi))
        if cohort == "1000G":
            pairs = [(g, ["CEU"]) for g in cfg3["populations_1kg"] if g != "CEU"]
        else:
            groups = absent + added
            pairs = [(g, declared[g]) for g in groups] + [(g, ctrl) for g in groups if declared[g] != ctrl]
        for g, ref in pairs:
            for k in (1, 5):
                h1 = kit.hit_matrix(c[c.population == g], k, genes)
                h0 = kit.hit_matrix(c[c.population.isin(ref)], k, genes)
                if not h1.size or not h0.size:
                    continue
                diff, lo, hi, boots = bs.crossed_diff(h1, h0, reps, rng_diff, return_boots=True)
                primary = primary_family and cohort == "HGDP" and g in absent and k == 1 and ref == declared.get(g)
                diffs.append(dict(method=name, cohort=cohort, group=g, reference="+".join(ref), k=k,
                                  n_genomes=h1.shape[0], n_diseases=int((~np.isnan(h1)).any(axis=0).sum()),
                                  difference=diff, ci_low=lo, ci_high=hi, mdd=bs.mdd(boots, alpha, power),
                                  p_boot=p_boot(boots), family="primary" if primary else "secondary",
                                  p_holm=np.nan, verdict=verdict(lo, hi, margin)))
    diffs = pd.DataFrame(diffs)
    if not diffs.empty:
        m = diffs.family == "primary"
        if m.any():
            diffs.loc[m, "p_holm"] = holm(diffs.loc[m, "p_boot"].to_numpy(float))
    return pd.DataFrame(recall), diffs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--results", help="TSV of ranks (see above)")
    src.add_argument("--baseline", choices=("exomiser", "lirical"), help="re-score a tool from the paper")
    ap.add_argument("--name", default=None, help="method name used in the output")
    ap.add_argument("--cases", default=None, help="cases.tsv from scripts/build_cases.py (needed for conditions the "
                                                   "paper did not rank, e.g. another threshold)")
    ap.add_argument("--rule", default="grpmax")
    ap.add_argument("--threshold", default="0.01")
    ap.add_argument("--metric", choices=("gene", "variant"), default="gene", help="--baseline only (Exomiser)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.baseline:
        name = a.name or a.baseline
        d = baseline_hits(a.baseline, a.rule, a.threshold, a.metric)
    else:
        name = a.name or Path(a.results).stem
        d = load_results(Path(a.results), a.rule, a.threshold, Path(a.cases) if a.cases else None)
    recall, diffs = score(d, name, primary_family=not (a.baseline and a.metric == "variant"))
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    recall.to_csv(out / "recall.tsv", sep="\t", index=False)
    diffs.to_csv(out / "differences.tsv", sep="\t", index=False)
    show = recall[recall.k == 1][["cohort", "group", "n_genomes", "recall", "ci_low", "ci_high"]]
    print(f"{name}: recall at rank 1 ({a.rule}, {a.threshold})\n" + show.to_string(index=False, float_format="%.3f"))
    if not diffs.empty:
        v = diffs[diffs.k == 1][["cohort", "group", "reference", "difference", "ci_low", "ci_high", "verdict"]]
        print("\ndifference from the comparison group at rank 1\n" + v.to_string(index=False, float_format="%.3f"))
    print(f"\nwritten: {out / 'recall.tsv'}, {out / 'differences.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
