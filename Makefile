# EQUIP-RD benchmark. Python and its packages come from uv (`uv sync`); the HGDP rebuild also needs bcftools.
PY ?= uv run python

.PHONY: all test verify verify-quick figures baselines hgdp hgdp-fetch hgdp-extract hgdp-build sanitize-check clean

## Offline checks: unit tests, full reproduction check, release hygiene.
all: test verify sanitize-check

## Unit tests (a few seconds).
test:
	uv run pytest

## Rebuild every 1000 Genomes case, re-score the paper's tools and predictor, check contracts (about 2 minutes).
verify:
	$(PY) scripts/verify.py

verify-quick:
	$(PY) scripts/verify.py --quick

## The paper's figures from data/source_data into work/figures.
figures:
	$(PY) scripts/make_figures.py --out work/figures

## The paper's tools re-scored into results/baselines (recall and differences, group-maximum rule, 1%).
baselines:
	$(PY) scripts/score.py --baseline exomiser --out results/baselines/exomiser
	$(PY) scripts/score.py --baseline lirical --out results/baselines/lirical

## The 140 HGDP genomes from public sources (about 11 GB of downloads, under an hour of computing).
hgdp: hgdp-fetch hgdp-extract hgdp-build

hgdp-fetch:
	$(PY) scripts/hgdp/fetch.py

hgdp-extract:
	scripts/hgdp/extract.sh

hgdp-build:
	$(PY) scripts/hgdp/build.py

## Fail if a machine path, credential, restricted score or HGDP genotype file is about to be published.
sanitize-check:
	$(PY) tools/sanitize_release.py

clean:
	rm -rf work results
