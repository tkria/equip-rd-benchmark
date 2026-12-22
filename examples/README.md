# Examples

Two short scripts that run offline after `uv sync`. Both write to `work/examples/`.

## 1. A variant effect predictor

```sh
uv run python examples/predictor.py
```

This ranks each causal variant among the candidate variants of its genome by score alone, then scores the ranks. It
uses the AlphaMissense scores in `data/predictors/` and reproduces the paper's AlphaMissense recall exactly, so it is
also a quick check that your installation works. Expected output (a few seconds):

```
Recall at rank 1 (95% interval), over 136 diseases with a scored causal variant
       recall  ci_low  ci_high
group
CEU     0.250   0.177    0.328
FIN     0.324   0.247    0.403
CHB     0.378   0.293    0.464
PJL     0.263   0.189    0.344
MXL     0.289   0.212    0.370
YRI     0.228   0.160    0.304
```

The table of differences from CEU follows, and the plot is saved in `work/examples/predictor/recall_rank1.png`.

To test your own predictor, set `SCORES` and `COLUMN` at the top of the script to a TSV with a `variant_key` column
(`chrom:pos:ref:alt`, GRCh38) and a score column, higher meaning more damaging. Diseases whose causal variant your
predictor does not score are left out. Recall is therefore over the diseases it scores: 136 for AlphaMissense, which
scores missense variants only.

## 2. A method run on the cases, end to end

```sh
uv run python examples/gene_ranker.py
```

This builds the cases for 12 missense diseases in all 120 1000 Genomes genomes (1,440 cases), runs `my_method` on each
case's VCF and phenopacket, records the rank of the causal variant and scores the ranks. It takes under a minute.

`my_method` is a placeholder. It ranks variants by AlphaMissense score and ignores the phenotype, so its numbers say
nothing about real tools. To evaluate your tool, replace the body of `my_method` with a call to it. The function
receives two paths:

- **VCF**: GRCh38, a single sample, genotypes only. It holds the genome's candidate variants, the causal variant included.
- **Phenopacket**: GA4GH v2, with HPO terms only.

It returns the variants (or genes) in ranked order. If your tool ranks genes, compare against the `gene` column of
`cases.tsv` instead of the causal variant. Use `--diseases 300` for the full set.

For a tool that runs outside Python, use `scripts/build_cases.py` and `scripts/score.py` directly, as in the main
README. `scripts/runners/` has the runners for Exomiser and LIRICAL that the paper used.

Before you report results, read "Before you start" in [`docs/ADDING_A_METHOD.md`](../docs/ADDING_A_METHOD.md). The
causal variants entered ClinVar after July 2024, so a method that uses later ClinVar data can find them from the
variant alone.
