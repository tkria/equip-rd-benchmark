#!/usr/bin/env python3
"""Predictor scores (dbNSFP 4.1a, AlphaMissense) for every variant any iteration-3 background carries
plus the catalogue-v2 causal alleles. Reuses the frozen extractor unchanged (exact-key matching,
first-non-missing multi-value policy) by pointing its NS/UNIQ/RS constants at iteration-3 paths.
Raw dbNSFP/AlphaMissense sources are read through a symlink to the archive; only the compact
score tables (a few tens of MB) are written here.

    uv run python scripts/it3/extract_predictors.py --resource alphamissense|dbnsfp
"""
from __future__ import annotations
import csv, importlib.util, sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
spec = importlib.util.spec_from_file_location("ves", ROOT / "scripts/vep_extract_scores.py")
ves = importlib.util.module_from_spec(spec); spec.loader.exec_module(ves)

NS = ROOT / "data/interim/it3/predictors"
RS = ROOT / "results/gates/g_predictors"
(NS).mkdir(parents=True, exist_ok=True); (RS / "gates").mkdir(parents=True, exist_ok=True)
src = NS / "source"
if not src.exists():
    src.symlink_to(ROOT / "data/interim/vep_af_amplification_v1/source")
uniq = NS / "unique_variants.tsv"
if not uniq.exists():
    keys = set()
    for d in ("1kg120", "hgdp140"):
        for p in sorted((ROOT / f"data/interim/it3/freq/{d}").glob("chr*.parquet")):
            t = pd.read_parquet(p, columns=["chrom", "pos", "ref", "alt"]).drop_duplicates()
            keys |= set(zip(t.chrom.astype(str), t.pos.astype(int), t.ref.astype(str), t.alt.astype(str)))
    for r in csv.DictReader(open(ROOT / "data/manifests/it3/catalogue_v2/causal_variants_it3_catalogue_v2.tsv"), delimiter="\t"):
        c, p, ref, alt = r["variant_key"].split(":"); keys.add((c, int(p), ref, alt))
    with open(uniq, "w") as h:
        h.write("chrom\tpos\tref\talt\tvariant_key\n")
        for c, p, r, a in sorted(keys):
            h.write(f"{c}\t{p}\t{r}\t{a}\t{c}:{p}:{r}:{a}\n")
    print(f"unique variants: {len(keys):,}")
ves.NS, ves.UNIQ, ves.RS = NS, uniq, RS
sys.exit(ves.main())
