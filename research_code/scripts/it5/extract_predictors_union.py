#!/usr/bin/env python3
"""Iteration 5 (A1): predictor scores and BayesDel frequency context for the full benchmark universe.

Universe = every variant carried by the 120 1000 Genomes and 146 HGDP backgrounds (six of them from a group not in this release) + the 300 causal alleles of
the union catalogue. Reuses the frozen extractors unchanged by pointing their path constants at iteration-5 locations:
  scripts/vep_extract_scores.py      -> data/interim/it5/predictors/scores/{dbnsfp,alphamissense}.tsv
  scripts/it4/extract_dbnsfp_context.py -> data/interim/it5/predictors/context.tsv
Check (iteration5 design, fallback "stop"): on every key present in the iteration-3/4 tables, every column is identical.

    uv run python scripts/it5/extract_predictors_union.py --step universe|dbnsfp|alphamissense|context|check
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
NS = ROOT / "data/interim/it5/predictors"
RS = ROOT / "results/gates/it5_predictors"
UNIQ = NS / "unique_variants.tsv"
OLD = {"dbnsfp": ROOT / "data/interim/it3/predictors/scores/dbnsfp.tsv",
       "alphamissense": ROOT / "data/interim/it3/predictors/scores/alphamissense.tsv",
       "context": ROOT / "data/interim/it4/predictors/context.tsv"}
NEW = {"dbnsfp": NS / "scores/dbnsfp.tsv", "alphamissense": NS / "scores/alphamissense.tsv", "context": NS / "context.tsv"}
UNION = ROOT / "data/manifests/it4/catalogue_union_v2_v3.tsv"


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def universe() -> None:
    keys = set()
    for d in ("it3/freq/1kg120", "it4/freq/hgdp146"):
        for p in sorted((ROOT / "data/interim" / d).glob("chr*.parquet")):
            t = pd.read_parquet(p, columns=["chrom", "pos", "ref", "alt"]).drop_duplicates()
            keys |= set(zip(t.chrom.astype(str), t.pos.astype(int), t.ref.astype(str), t.alt.astype(str)))
    for r in csv.DictReader(open(UNION), delimiter="\t"):
        c, p, ref, alt = r["variant_key"].split(":"); keys.add((c, int(p), ref, alt))
    NS.mkdir(parents=True, exist_ok=True)
    with open(UNIQ, "w") as h:
        h.write("chrom\tpos\tref\talt\tvariant_key\n")
        for c, p, r, a in sorted(keys):
            h.write(f"{c}\t{p}\t{r}\t{a}\t{c}:{p}:{r}:{a}\n")
    print(f"unique variants: {len(keys):,}")


def check() -> int:
    bad = 0
    for name in ("dbnsfp", "alphamissense", "context"):
        old = pd.read_csv(OLD[name], sep="\t", dtype=str, keep_default_na=False).set_index("variant_key")
        new = pd.read_csv(NEW[name], sep="\t", dtype=str, keep_default_na=False).set_index("variant_key")
        missing = old.index.difference(new.index)
        cols = [c for c in old.columns if c in new.columns]
        a, b = old[cols], new.loc[old.index.intersection(new.index), cols].reindex(old.index)
        diff = int((a.to_numpy() != b.to_numpy()).sum())
        print(f"{name}: old rows {len(old):,}, new rows {len(new):,}, old keys missing from new {len(missing):,}, "
              f"cells differing on old keys {diff:,} ({len(cols)} columns)")
        bad += len(missing) + diff
    cat = pd.read_csv(UNION, sep="\t", dtype=str)
    sc = pd.read_csv(NEW["dbnsfp"], sep="\t", dtype=str, keep_default_na=False).set_index("variant_key")
    am = pd.read_csv(NEW["alphamissense"], sep="\t", dtype=str, keep_default_na=False).set_index("variant_key")
    for role, sub in cat.groupby("case_set_id"):
        k = sub.variant_key
        print(f"causal {role}: {len(k)} alleles, dbNSFP rows {int(k.isin(sc.index).sum())}, AlphaMissense rows {int(k.isin(am.index).sum())} "
              f"(missense {int((sub.consequence == 'missense').sum())})")
    print("CHECK", "PASS" if bad == 0 else "FAIL")
    return 0 if bad == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--step", required=True, choices=("universe", "dbnsfp", "alphamissense", "context", "check"))
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    if a.step == "universe":
        universe(); return 0
    if a.step == "check":
        return check()
    if not UNIQ.exists():
        raise SystemExit("run --step universe first")
    src = NS / "source"
    if not src.exists():
        src.symlink_to(ROOT / "data/interim/vep_af_amplification_v1/source")
    (RS / "gates").mkdir(parents=True, exist_ok=True)
    if a.step in ("dbnsfp", "alphamissense"):
        ves = load(ROOT / "scripts/vep_extract_scores.py", "ves")
        ves.NS, ves.UNIQ, ves.RS = NS, UNIQ, RS
        sys.argv = [sys.argv[0], "--resource", a.step]
        return ves.main()
    import subprocess
    return subprocess.run([sys.executable, str(ROOT / "scripts/it4/extract_dbnsfp_context.py"), "--workers", str(a.workers),
                           "--uniq", str(UNIQ), "--out", str(NS)]).returncode


if __name__ == "__main__":
    raise SystemExit(main())
