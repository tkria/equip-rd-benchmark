<p align="center"><img src="docs/img/logo.svg" alt="EQUIP-RD" width="452"></p>

EQUIP-RD measures whether a rare-disease variant prioritisation method works as well for patients of African, Asian
or Indigenous ancestry as for patients of European ancestry. We place known pathogenic variants into the genomes of
260 people from 13 populations, give each simulated patient the phenotype terms of its disease, and record how often a
method ranks the causal gene first. The variant, the phenotype and the pipeline are the same for every genome, so a
difference between populations comes from the genomes and the reference data.

This repository holds the benchmark from our preprint: the data, code to build the cases and score a method, and the
per-case results of Exomiser, LIRICAL and DeepRare.

<p align="center"><img src="docs/img/overview.svg" alt="Overview: benchmark data, simulated patients, three steps where a method can be swapped in, and scoring" width="100%"></p>

## Getting started

You need Python 3.11 or later and [uv](https://docs.astral.sh/uv/). Everything below runs offline on a laptop.

```sh
git clone https://github.com/tkria/equip-rd-benchmark.git
cd equip-rd-benchmark
uv sync
uv run python examples/predictor.py    # a few seconds; reproduces the paper's AlphaMissense result
```

The two scripts in [`examples/`](examples/) show the whole workflow: one for a variant effect predictor, one that runs
a method on every case and scores it. To evaluate your own tool:

```sh
# 1. build the cases: one VCF and one phenopacket per disease and genome (36,000 cases, about 3 minutes)
uv run python scripts/build_cases.py --out work/cases

# 2. run your tool on each row of work/cases/cases.tsv and write a TSV with the columns case_id and rank
#    (the rank your tool gave the case's causal gene; empty if it was not returned)

# 3. score it: recall per population and the difference from the comparison group
uv run python scripts/score.py --results my_ranks.tsv --name MyTool --out results/mytool
```

The causal variants entered ClinVar after July 2024. A tool that uses later ClinVar data, or a language model that
can search the web, may find them from the variant alone. Please read
[Before you start](docs/ADDING_A_METHOD.md#before-you-start-your-method-may-already-know-the-answers) first.
[`docs/ADDING_A_METHOD.md`](docs/ADDING_A_METHOD.md) also covers frequency rules and the Exomiser and LIRICAL runners.

## What is in the benchmark

- 300 diseases, each with one causal coding SNV that ClinVar classifies as pathogenic or likely pathogenic and that
  was absent from the July 2024 ClinVar release, balanced across dominant and recessive inheritance and missense and
  nonsense variants.
- 120 genomes from the 1000 Genomes Project (Yoruba, Han Chinese, European, Finnish, Punjabi and Mexican-ancestry,
  20 each), all from populations represented in gnomAD; the European genomes are the comparison group.
- 140 genomes from the Human Genome Diversity Project: Oceanian, Biaka, Mbuti and Indigenous Amazonian individuals,
  groups that gnomAD does not include, and Yoruba, Han and French controls.
- gnomAD v4.1 frequency decisions for every variant under three filtering rules, AlphaMissense scores, the per-case
  ranks of the tools in the paper, and the tables behind every figure.

[`docs/DATASET_CARD.md`](docs/DATASET_CARD.md) describes each file and column, and
[`docs/data.md`](docs/data.md) lists sources, versions and terms.

The HGDP genotypes are not redistributed. `make hgdp` downloads the public release (about 11 GB) and rebuilds the 140
genomes, checking each against the files the paper used; the scripts then accept `--cohort HGDP`. See
[`docs/REBUILD.md`](docs/REBUILD.md).

## Reproducing the paper

```sh
make verify     # about 2 minutes: rebuilds every 1000 Genomes case and re-scores the paper's tools
make figures    # Figs 1-3 and S1-S4 from data/source_data
make hgdp       # the HGDP genomes, then `make verify` checks their cases too
make test       # unit tests
```

Bootstrap intervals from `scripts/score.py` use their own random stream, so they can differ from the paper's in the
third decimal. Point estimates are identical.

## Citation

If you use EQUIP-RD, please cite:

> Peres da Silva R, Breen J, Baynam G, Lassmann T. EQUIP-RD: a benchmark of ancestry disparity across rare-disease
> variant prioritisation. bioRxiv (2026).

```bibtex
@article{peresdasilva2026equiprd,
  title   = {{EQUIP-RD}: a benchmark of ancestry disparity across rare-disease variant prioritisation},
  author  = {Peres da Silva, Rafael and Breen, James and Baynam, Gareth and Lassmann, Timo},
  journal = {bioRxiv},
  year    = {2026}
}
```

Version 1.0.0 of the benchmark is archived at Zenodo: [doi:10.5281/zenodo.25533817](https://doi.org/10.5281/zenodo.25533817).

Please also cite the resources the data come from; [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) lists them.

## Licence

Code is under Apache-2.0 ([`LICENSE`](LICENSE)), and the data and documentation we made are under CC BY 4.0
([`LICENSE-DATA`](LICENSE-DATA)). Data derived from public resources keep those resources' terms. Scores from dbNSFP
(REVEL, ClinPred, BayesDel) are not included because their licence does not allow redistribution;
[`research_code/`](research_code/) shows how the paper extracted them.

## Contact

Please open an issue for questions or problems. EQUIP-RD was developed at Translational Intelligence, The Kids
Research Institute Australia, Perth; the corresponding author is Timo Lassmann.
