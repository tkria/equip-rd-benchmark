# Rebuilding the inputs

## The HGDP genomes (`make hgdp`)

| Step | Command | What it does | Time and space |
|---|---|---|---|
| fetch | `uv run python scripts/hgdp/fetch.py` | downloads the HGDP statistically phased call set (Sanger FTP, 6.3 GB), the GRCh38 reference used by the paper (3.3 GB) and the slim gnomAD v4.1 tables of this release (one 1.6 GB archive on Zenodo, unpacked and then deleted) into `work/hgdp/downloads`, each checked against `upstream.lock.json` | about 11 GB; a file already present with the right checksum is kept, so you can link your own copies there first |
| extract | `scripts/hgdp/extract.sh` | extracts the 140 genomes inside the analysis region with the paper's bcftools chain (split multi-allelic sites, normalise against the reference, drop alleles nobody carries) | a few minutes with `JOBS=4`; 14 MB |
| build | `uv run python scripts/hgdp/build.py` | writes one genome file per individual and the gnomAD decisions for every SNV × genome × rule, then compares every genome with `data/hgdp/expected_rebuild.tsv` | a few minutes; prints `HGDP_REBUILD_PASS` |

Needs bcftools (the paper used bcftools/htslib 1.24; set `BCFTOOLS` if it is not on your `PATH`) and curl.
Afterwards `make verify` also rebuilds the 126,000 HGDP cases (three rules) and compares them with the paper's.

On the authors' machine (macOS, bcftools 1.24) the rebuild reproduced all 140 genomes and all their frequency
decisions exactly, and every HGDP case of the paper.

## How the released data were made

`tools/import_from_research_repo.py` wrote every file under `data/` from the research repository; its docstring
lists what was taken and what was left out. The research pipeline that made those inputs is kept in
`research_code/` as a record. The files are unchanged except for a few lines that referred to an additional
HGDP group that the paper does not report and this repository does not include (listed under `adapted` in
`tools/import_record.json`; the same applies to the figure modules and `configs/poc.yaml`):

| Input | Made by (in `research_code/`) |
|---|---|
| analysis region | `scripts/build_coding_regions.py`, `scripts/build_callable_harmonised_region.py` |
| gnomAD coding panel | `scripts/build_gnomad_af_panel.py` (slim tables: `tools/make_gnomad_slim.sh`) |
| diseases | `scripts/it3/select_catalogue_v2.py` (first 100), `scripts/it4/select_catalogue_v3.py` (next 200) |
| phenotype profiles | `src/equip_rd/cases.py` (`build_profile`), `scripts/it4/freeze_profiles.py` |
| 1000 Genomes genomes | `scripts/it3/build_it3_caches.sh` |
| HGDP genomes | `scripts/it3/g7_extract_hgdp.sh` (as `scripts/hgdp/extract.sh` here) |
| frequency decisions | `scripts/it3/frequency_tables.py` |
| cases | `scripts/it3/make_runs.py` (as `scripts/build_cases.py` here) |
| Exomiser and LIRICAL runs | `scripts/run_exomiser.py`, `scripts/it3/rank_runs.py`, `scripts/it3/lirical_runs.py` (as `scripts/runners/` here) |
| DeepRare runs and judging | `scripts/it3/deeprare/run_genotype.py`, `scripts/it3/deeprare/score.py` |
| local reference panel | `scripts/it4/relatedness_king.py`, `scripts/it4/rescue_tables.py` |
| predictor scores and analysis | `scripts/it3/extract_predictors.py`, `scripts/it5/extract_predictors_union.py`, `scripts/it5/analyse_predictors.py` |
| recall tables | `scripts/it4/analyse_recall.py` (as `scripts/score.py` here) |

These scripts refer to paths of the research repository and to local tool installations, so they do not run in this
repository as they are. The steps this repository does run (`build_cases.py`, `score.py`, `rank_by_score.py`, the
Exomiser and LIRICAL runners, the HGDP rebuild) use the same functions and are checked against the paper by `make verify`.
