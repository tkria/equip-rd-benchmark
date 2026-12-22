# Data: sources, versions and terms

Every file under `data/` is pinned by `data/SHA256SUMS` and was written by `tools/import_from_research_repo.py` from
the research repository of the paper (commit recorded in `tools/import_record.json`). Nothing under `data/` is edited
by hand. Every file the repository downloads is pinned in `upstream.lock.json`; a download whose checksum differs is
rejected.

## Sources

| Source | Version | Used for | Redistributed here |
|---|---|---|---|
| ClinVar VCF (GRCh38) | 20260728 (selection); 20240730 (absence check) | the 300 causal variants | variant, identifiers, classification and review status |
| Human Phenotype Ontology `hp.json`, `phenotype.hpoa` | v2026-06-23 | phenotype profiles | HPO term identifiers |
| 1000 Genomes high-coverage phased panel (NYGC) | 20220422_3202_phased_SNV_INDEL_SV | 120 genomes | coding SNVs and genotypes |
| HGDP statistically phased call set (Bergström *et al.* 2020) | hgdp_wgs.20190516 | 140 genomes | **no genotypes**: sample identifiers, checksums, ranks and counts only |
| gnomAD exome sites | v4.1 | frequency filter | per-variant decisions for the 1000 Genomes genomes and the causal variants; slim per-chromosome tables (one archive on Zenodo, doi:10.5281/zenodo.25533817) |
| gnomAD down-sampled subsets | v4.1 | reference-size analysis | aggregate results only (`data/source_data/reference_size_*`) |
| MANE | v1.5 Select and Plus Clinical | analysis region | interval file |
| GIAB genome stratifications | v3.6 (low mappability and segmental duplications) | analysis region | interval file (subtracted) |
| AlphaMissense | hg38 predictions | predictor analysis | scores of the benchmark variants |
| dbNSFP | 4.1a (REVEL, ClinPred, BayesDel) | predictor analysis | **no scores**: aggregate results only |
| Exomiser | 15.1.0, data 2406 | gene prioritisation | per-case ranks |
| LIRICAL | 2.4.1 | gene prioritisation | per-case ranks |
| DeepRare | MAGIC-AI4Med/DeepRare commit 7897820 with local run patches, genotype-aware mode, Exomiser 14.1.0 with data 2402, Claude Haiku 5.5; judged by Claude Sonnet 5.5 | agentic diagnosis | per-case ranks (no answers) |

## What the release decisions were, and why

- **HGDP genotypes are not redistributed.** The HGDP release places no restriction on analyses, but the authors chose
  to leave the genotypes with their source release. `make hgdp` rebuilds them from it and checks them against
  `data/hgdp/expected_rebuild.tsv`, so the benchmark is the same for everyone.
- **dbNSFP scores are not redistributed.** dbNSFP's academic release is licensed for non-commercial use without
  derivatives, and REVEL is non-commercial. The paper's results for these predictors are in `data/source_data`.
- **AlphaMissense scores are redistributed** for the benchmark variants only (CC BY 4.0 since March 2024).
- **gnomAD-derived data are redistributed** (CC0), as decisions per variant and as slim tables restricted to the
  analysis region and to the fields the frequency rules read.
- **DeepRare answers are not redistributed.** They are language-model text about simulated patients; the ranks are
  enough to compare with it.

## Privacy

No controlled-access or clinical data. The genomes are from public projects whose participants consented to open
release. Sample identifiers are those published by the projects. No sex, age or location of any individual is
included.
