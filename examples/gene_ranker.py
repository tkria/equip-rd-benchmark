#!/usr/bin/env python3
"""Example 2: run a method on the benchmark cases, end to end.

Builds the cases for a small subset (missense diseases, every 1000 Genomes genome), runs a method on each case's VCF
and phenopacket, writes one rank per case and scores it.

The method here, `my_method`, is a placeholder that ranks a case's variants by their AlphaMissense score. It ignores
the phenotype, so it is a baseline, not a diagnostic tool. Replace it with a call to your own tool: it receives the
paths of the VCF and the phenopacket and must return the variants or genes in ranked order.

    uv run python examples/gene_ranker.py                 # 12 diseases x 120 genomes, under a minute
    uv run python examples/gene_ranker.py --diseases 300  # all diseases
"""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "work/examples/gene_ranker"
SCORES = pd.read_csv(ROOT / "data/predictors/alphamissense.tsv", sep="\t", usecols=["variant_key", "AlphaMissense"])
SCORES = SCORES.drop_duplicates("variant_key").set_index("variant_key").AlphaMissense


def read_vcf(path: Path) -> list[str]:
    """The case's variants as chrom:pos:ref:alt."""
    with gzip.open(path, "rt") as fh:
        rows = [line.split("\t", 5) for line in fh if not line.startswith("#")]
    return [f"{c}:{p}:{r}:{a}" for c, p, _, r, a, _ in rows]


def read_phenotypes(path: Path) -> list[str]:
    """HPO term identifiers of the simulated patient."""
    return [f["type"]["id"] for f in json.loads(path.read_text()).get("phenotypicFeatures", [])]


def my_method(vcf: Path, phenopacket: Path) -> list[str]:
    """Placeholder method: variants sorted by AlphaMissense score, highest first; unscored variants last."""
    variants = read_vcf(vcf)
    _ = read_phenotypes(phenopacket)          # a real tool would use these
    return sorted(variants, key=lambda v: -SCORES.get(v, float("-inf")))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--diseases", type=int, default=12, help="number of missense diseases to use")
    ap.add_argument("--genomes", nargs="*", default=None, help="genome_id values (default: all 1000 Genomes genomes)")
    a = ap.parse_args()

    diseases = pd.read_csv(ROOT / "data/diseases.tsv", sep="\t")
    genes = diseases[diseases.consequence == "missense"].gene.head(a.diseases).tolist()
    cases_dir = OUT / "cases"
    cmd = [sys.executable, "scripts/build_cases.py", "--out", str(cases_dir), "--genes", *genes]
    if a.genomes:
        cmd += ["--genomes", *a.genomes]
    subprocess.run(cmd, cwd=ROOT, check=True)

    # The method sees only the VCF and the phenopacket. The answer (the causal variant of the case's disease) is
    # looked up afterwards, to record the rank the method gave it.
    cases = pd.read_csv(cases_dir / "cases.tsv", sep="\t", dtype={"case_id": str}, keep_default_na=False)
    causal = diseases.set_index("gene").variant_key
    rows = []
    for c in cases[cases.case_id != ""].itertuples():
        ranked = my_method(cases_dir / c.vcf, cases_dir / c.phenopacket)
        answer = causal[c.gene]
        rows.append({"case_id": c.case_id, "rank": ranked.index(answer) + 1 if answer in ranked else ""})
    ranks = OUT / "my_ranks.tsv"
    pd.DataFrame(rows).to_csv(ranks, sep="\t", index=False)

    subprocess.run([sys.executable, "scripts/score.py", "--results", str(ranks), "--cases", str(cases_dir / "cases.tsv"),
                    "--name", "my_method", "--out", str(OUT)], cwd=ROOT, check=True)
    recall = pd.read_csv(OUT / "recall.tsv", sep="\t")
    print(f"\nRecall of my_method over {len(genes)} diseases")
    print(recall.pivot_table(index="group", columns="k", values="recall").round(2).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
