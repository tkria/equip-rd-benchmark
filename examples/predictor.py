#!/usr/bin/env python3
"""Example 1: evaluate a variant effect predictor.

Uses the AlphaMissense scores shipped in data/predictors/ as the "new" predictor. Replace SCORES and COLUMN with a
table of your own scores (columns variant_key = chrom:pos:ref:alt on GRCh38, and a score, higher = more damaging).

Steps: rank each causal variant among its genome's candidates by score alone, score the ranks, then compare recall at
rank 1 with the paper's value for AlphaMissense (they agree exactly) and plot recall by population.

    uv run python examples/predictor.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "work/examples/predictor"
SCORES = ROOT / "data/predictors/alphamissense.tsv"
COLUMN = "AlphaMissense"
POPULATIONS = ["CEU", "FIN", "CHB", "PJL", "MXL", "YRI"]


def run(*args: str) -> None:
    subprocess.run([sys.executable, *args], cwd=ROOT, check=True)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    run("scripts/rank_by_score.py", "--scores", str(SCORES), "--column", COLUMN, "--out", str(OUT / "ranks.tsv"))
    run("scripts/score.py", "--results", str(OUT / "ranks.tsv"), "--name", COLUMN, "--out", str(OUT))

    recall = pd.read_csv(OUT / "recall.tsv", sep="\t")
    diffs = pd.read_csv(OUT / "differences.tsv", sep="\t")
    r1 = recall[recall.k == 1].set_index("group").loc[POPULATIONS]

    # the paper's value for the same predictor and condition (grpmax rule at 1%)
    paper = pd.read_csv(ROOT / "data/source_data/predictor_recall.tsv", sep="\t")
    paper = paper[(paper.predictor == "AlphaMissense") & (paper.cohort == "1KG") & (paper.condition == "gnomad")
                  & (paper.score == "observed") & (paper.k == 1)].set_index("group").recall
    if COLUMN == "AlphaMissense":
        gap = (r1.recall - paper.reindex(r1.index)).abs().max()
        print(f"largest difference from the paper's AlphaMissense recall at rank 1: {gap:.2g}")

    print("\nRecall at rank 1 (95% interval), over", int(r1.n_diseases.iloc[0]), "diseases with a scored causal variant")
    print(r1[["recall", "ci_low", "ci_high"]].round(3).to_string())
    print("\nDifference from CEU at rank 1")
    print(diffs[diffs.k == 1].set_index("group")[["difference", "ci_low", "ci_high", "verdict"]].round(3).to_string())

    fig, ax = plt.subplots(figsize=(4.5, 2.6))
    y = range(len(r1))
    ax.errorbar(r1.recall, y, xerr=[r1.recall - r1.ci_low, r1.ci_high - r1.recall], fmt="o", color="#284f8f",
                capsize=2, lw=1)
    ax.axvline(r1.loc["CEU", "recall"], color="#8a8a8a", lw=0.8, ls="--")
    ax.set_yticks(list(y), r1.index)
    ax.invert_yaxis()
    ax.set_xlabel("Recall at rank 1 (score alone)")
    ax.set_title(f"{COLUMN}, 1000 Genomes, grpmax rule at 1%", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "recall_rank1.png", dpi=200)
    print(f"\nplot: {(OUT / 'recall_rank1.png').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
