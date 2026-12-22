# Evaluating your method

A diagnostic pipeline has three steps that EQUIP-RD can isolate: the frequency filter, a variant effect predictor
and gene prioritisation. Each has an entry point below. Whatever the step, the result is the same pair of tables
(`recall.tsv`, `differences.tsv`) as in the paper, so your method can be read against the paper's tools.

All commands run from the repository root after `uv sync`. Commands default to the paper's main condition: the
1000 Genomes genomes, the group-maximum rule at 1%, each genome's own alleles removed from gnomAD
(leave-self-out). Add `--cohort HGDP` after `make hgdp` for the HGDP genomes.

## Before you start: your method may already know the answers

The 300 causal variants were classified pathogenic in ClinVar between July 2024 and July 2026: each is in ClinVar
release 20260728 and absent from release 20240730, the release in the Exomiser data the paper used. A resource built
from a later ClinVar release can contain the answer. A method that uses it can then find the causal variant from the
variant alone, whatever the genome or the phenotype. Recall is inflated, and differences between populations are
hidden, because the variant is found in every genome.

| Route | What to do |
|---|---|
| Variant databases shipped with the tool (ClinVar, whitelists built from it, ACMG-style classification) | Use data released no later than July 2024, or switch the ClinVar features off. For Exomiser: data release 2406 with the ClinVar whitelist off, as `scripts/runners/exomiser.py` does; later data releases bundle later ClinVar releases. |
| Variant effect predictors trained or calibrated on ClinVar | Check the predictor's training data. One trained on ClinVar after July 2024 may have seen these variants as labels. |
| Language models and agents | Switch off web search and database lookups at run time (the paper did for DeepRare). A model trained on data after July 2024 may have seen the ClinVar records or publications of these variants; this cannot be switched off, so report the model and its training cut-off. |
| Any lookup of ClinVar, HGMD or the literature while ranking | Do not allow it. |

Report the release of every resource your method uses. Results that use resources later than July 2024 are not
comparable with the paper's tools.

## 1. A gene or variant prioritisation tool

Build the cases, run your tool on each, record the rank of the causal gene, score.

```sh
uv run python scripts/build_cases.py --out work/cases
```

`work/cases/cases.tsv` has one row per disease × genome:

| Column | Meaning |
|---|---|
| `case_id` | identifier of the case's inputs (a content hash; empty when the causal variant was filtered out) |
| `gene`, `genome_id`, `sample_id`, `population`, `cohort` | the answer and the genome; **do not give `gene` to your method** |
| `rule`, `threshold`, `leave_self_out` | the frequency condition |
| `causal_retained` | 0 if the filter removed the causal variant: no inputs are written and the case is a miss |
| `n_candidates` | variants in the VCF, causal variant included |
| `inheritance_modes` | the inheritance mode in Exomiser's terms (`AD`, or `AR_HOM_ALT|AR_COMP_HET`), if your tool takes one |
| `vcf`, `phenopacket` | the inputs, relative to the output directory |

Each VCF is a single-sample VCF 4.2 (GRCh38, chr1–chr22, `GT` only) with the genome's candidate SNVs and the causal
variant. Each phenopacket is a GA4GH Phenopacket v2 with the HPO terms only (no diagnosis, gene or variant). Run your
tool on each pair, then write a TSV:

```
case_id	rank
b60fa12055cace9b44ef	1
35afed7ec98b5a241194	14
3682711cb5957260b161
```

`rank` is the rank your tool gave the causal gene; leave it empty (or 0) if the gene was not returned. Count ties
against the causal gene if your tool reports tied ranks. Then:

```sh
uv run python scripts/score.py --results my_ranks.tsv --name MyTool --out results/mytool
```

A case missing from your file is treated as not run: it is left out and reported, never counted as a miss. A case
whose causal variant was filtered out is a miss whatever your file says. Instead of `case_id` you can give `gene` and
`genome_id` (with `--rule` and `--threshold` if not the default).

To compare, `make baselines` scores the paper's Exomiser and LIRICAL the same way, and `data/baselines/` holds their
per-case ranks for your own comparisons (for example, the cases where your tool and Exomiser disagree).

**Running Exomiser or LIRICAL as in the paper.** `scripts/runners/` runs either tool on built cases with the paper's
settings and writes a results file for `score.py`; it is also a template for wrapping your own tool.

```sh
uv run python scripts/build_cases.py --genes FBN1 CFTR --genomes CEU_NA06984 YRI_NA18486 --out work/demo

# Exomiser 15.1.0 with data release 2406 (hg38 and phenotype), Java 21
uv run python scripts/runners/exomiser.py --cases work/demo --jar exomiser-cli-15.1.0.jar \
    --data <folder with 2406_hg38 and 2406_phenotype> --out work/demo/exomiser.tsv

# LIRICAL 2.4.1; its data directory from `lirical download`, with hp.json and phenotype.hpoa of HPO release 2026-06-23
uv run python scripts/runners/lirical.py --cases work/demo --jar lirical-cli-2.4.1.jar \
    --data <lirical data directory> --exomiser-hg38 <.../2406_hg38> --out work/demo/lirical.tsv

uv run python scripts/score.py --results work/demo/exomiser.tsv --cases work/demo/cases.tsv --name Exomiser --out results/demo
```

Exomiser runs with the paper's analysis files (`configs/tools/exomiser_analysis_*.yml`): no frequency sources, so the
benchmark's filter is the only frequency treatment; REVEL and MVP for pathogenicity; the disease's inheritance mode;
and the ClinVar whitelist off. LIRICAL applies its own frequency factor from the Exomiser data, which cannot be
switched off. `configs/tools/paper_tool_data.sha256` lists the checksums of the jars and data the paper used; run
`shasum -a 256 -c` on it from the folder that holds them. With other releases the ranks will differ from
`data/baselines/`. With the paper's releases the runners reproduce its ranks: on 24 test cases, every Exomiser gene and
variant rank (1 to 261) and every LIRICAL rank was identical to `data/baselines/`.

## 2. A variant effect predictor

You need only a table of scores. Rank the causal variant among each genome's candidates by your score alone, then
score the ranks:

```sh
uv run python scripts/rank_by_score.py --scores my_scores.tsv --column MyScore --out work/myscore_ranks.tsv
uv run python scripts/score.py --results work/myscore_ranks.tsv --name MyScore --out results/myscore
```

`my_scores.tsv` has a column `variant_key` (`chr:pos:ref:alt`, GRCh38, e.g. `chr2:215001636:G:A`) and your score,
higher meaning more damaging. Score the candidates (the SNVs in `data/genomes_1000g/`) and the causal variants
(`data/diseases.tsv`); leave out what your predictor does not score. As in the paper, the rank is
1 + the number of the genome's candidates scoring at least as high as the causal variant (ties count against it),
unscored candidates never count, and recall is over the diseases whose causal variant is scored.

**Worked example.** `data/predictors/alphamissense.tsv` holds AlphaMissense scores; with `--scores
data/predictors/alphamissense.tsv --column AlphaMissense` the commands above give the paper's AlphaMissense results
for 1000 Genomes exactly (`make verify` checks this).

**A predictor that uses allele frequency** takes it partly from data that include the 1000 Genomes individuals, so its
scores for their variants are not independent of the genome being tested. The paper therefore did not compare such
predictors across 1000 Genomes populations (paper, Methods). Compare them on the HGDP genomes.

**Candidate counts after a cutoff.** The paper also reports how many candidates pass each predictor's cutoff per
genome, relative to the comparison group (`data/source_data/predictor_candidate_ratio.tsv`). To do this for your
predictor, count per genome the candidates (from `data/frequency_1000g`, kept by the rule at 1%) whose score passes
your cutoff, and compare medians between populations.

## 3. A frequency rule

A rule decides, for every variant a genome carries, whether it stays a candidate at a threshold. Write your
decisions as Parquet files in the format of `data/frequency_1000g/`:

| Column | Meaning |
|---|---|
| `background_id` | the genome (`genome_id`), or `CAUSAL__<gene>` for the decision on that disease's causal variant |
| `chrom`, `pos`, `ref`, `alt`, `alt_count` | the variant and the genome's allele count |
| `rule` | your rule's name |
| `lso` | `True` if the genome's own alleles were removed from your reference (needed for 1000 Genomes genomes, which are in gnomAD), else `False` |
| `status` | free text describing the evidence (e.g. `present`, `site_absent`) |
| `action` | `evaluate` (compare `af` with the threshold) or `retain_as_candidate` (keep whatever the threshold) |
| `af` | the frequency compared with the threshold; empty when there is none, never 0 |

A variant stays a candidate if `action` is `retain_as_candidate`, or `action` is `evaluate` and `af` is below the
threshold. Include one `CAUSAL__<gene>` row per disease: a rule that removes a causal variant must pay for it as a
miss. Then:

```sh
uv run python scripts/build_cases.py --rule myrule --frequency-dir my_rule_tables/ --out work/cases_myrule
```

`cases.tsv` now gives the candidate count per case (`n_candidates`) and the causal variants your rule removes
(`causal_retained = 0`). To see the effect on ranking, run a prioritisation tool on these cases (section 1) and score
with `--cases work/cases_myrule/cases.tsv`. The paper's local reference panel for the groups without reference data was added in this
way (`research_code/scripts/it4/rescue_tables.py`).

## What counts as a result

The paper's question is not how well a method performs but whether it performs equally well across populations. Read
`differences.tsv` first: `difference` is a group's recall minus its comparison group's over the same diseases,
with a 95% interval; `verdict` is `equivalent` when the whole interval lies within ± 0.10, `lower` or `higher` when it
excludes zero, otherwise `not_resolved`. The comparisons of the groups without reference data with their controls at rank 1 form the
primary family, adjusted by the Holm method (`p_holm`). `mdd` is the smallest difference the comparison could have
detected. Report what your method costs next to what it gains: for a frequency rule, how many real causal variants it
removes (`local_panel_risk_model.tsv` shows how the paper did this for the local panel).
