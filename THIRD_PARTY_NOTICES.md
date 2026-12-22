# Third-party notices

This repository's code is licensed under Apache-2.0 (`LICENSE`) and its own data and documentation under CC BY 4.0
(`LICENSE-DATA`). The data are derived from the resources below, which belong to others and keep their own terms.
Please cite them when you use the data.

## Data redistributed here (derived)

| Resource | Version | In this repository | Terms |
|---|---|---|---|
| 1000 Genomes Project, high-coverage call set (New York Genome Center) | phased panel 20220422 | coding SNVs and genotypes of 120 genomes (`data/genomes_1000g`) | open, without access or use restrictions; cite Byrska-Bishop *et al.* 2022 and the 1000 Genomes Project Consortium 2015 |
| gnomAD | v4.1 exomes | frequency decisions (`data/frequency_1000g`, `data/causal_frequency.tsv`); slim per-chromosome tables archived on Zenodo | CC0 1.0; please acknowledge gnomAD (Guez *et al.* 2026, medRxiv, doi:10.64898/2026.03.23.26349081) |
| ClinVar | 20260728, 20240730 | causal variants and their classification (`data/diseases.tsv`) | public, without restriction (NCBI); cite Landrum *et al.* |
| Human Phenotype Ontology | v2026-06-23 | term identifiers in the phenotype profiles | HPO terms of use (https://hpo.jax.org/license); cite the HPO (Gargano *et al.* 2024) and the release |
| OMIM | via ClinVar and HPO | disease identifiers and names only | identifiers cited; no OMIM content is redistributed |
| AlphaMissense | hg38 predictions | scores for the benchmark variants (`data/predictors`) | CC BY 4.0; cite Cheng *et al.* 2023 |
| MANE | v1.5 | analysis region (`data/analysis_region.bed.gz`) | public (NCBI, EMBL-EBI) |
| GIAB genome stratifications | v3.6 | analysis region | public (NIST) |

## Data not redistributed

| Resource | Why | How to obtain |
|---|---|---|
| Human Genome Diversity Project genomes (Bergström *et al.* 2020) | released without restriction on analyses; the authors chose not to redistribute them | `make hgdp` downloads the public release and rebuilds the 140 genomes |
| dbNSFP 4.1a (REVEL, ClinPred, BayesDel scores) | academic, non-commercial use, no derivatives; REVEL non-commercial | from dbNSFP; `research_code/scripts/it5/extract_predictors_union.py` |
| Exomiser data releases 2406 and 2402 | not needed to use the benchmark | https://github.com/exomiser/Exomiser |
| DeepRare outputs (language-model answers) | generated text; only ranks are released | |

## Software referenced (not included)

| Software | Version | Licence |
|---|---|---|
| Exomiser | 15.1.0 (DeepRare: 14.1.0) | AGPL-3.0 |
| LIRICAL | 2.4.1 | The Jackson Laboratory non-commercial licence |
| DeepRare | MAGIC-AI4Med/DeepRare commit 7897820 (with local run patches) | CC BY-NC 4.0 |
| bcftools / htslib | 1.24 | MIT/Expat |
