"""The examples run and give the expected results."""
import subprocess
import sys

import pandas as pd

from conftest import ROOT


def test_predictor_example_reproduces_paper():
    run = subprocess.run([sys.executable, "examples/predictor.py"], cwd=ROOT, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-2000:]
    assert "largest difference from the paper's AlphaMissense recall at rank 1: 0\n" in run.stdout


def test_gene_ranker_example_runs():
    genomes = ["CEU_NA06984", "CEU_NA06985", "YRI_NA18486", "YRI_NA18488"]
    run = subprocess.run([sys.executable, "examples/gene_ranker.py", "--diseases", "3", "--genomes", *genomes],
                         cwd=ROOT, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-2000:]
    ranks = pd.read_csv(ROOT / "work/examples/gene_ranker/my_ranks.tsv", sep="\t")
    assert len(ranks) == 3 * len(genomes)
    assert (ranks["rank"] >= 1).all()
