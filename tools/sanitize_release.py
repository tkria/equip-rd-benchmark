#!/usr/bin/env python3
"""Fail if anything that must not be published is in the files git would publish. Prints SANITIZE_CHECK_PASS.

  - machine paths, credentials, e-mail addresses, cluster identifiers, a .env file;
  - per-variant scores from dbNSFP (REVEL, ClinPred, BayesDel; non-commercial, no derivatives) in any data file;
  - HGDP genotype-level data: data/ may name HGDP genomes (IDs, ranks, counts, checksums) but its genome files,
    frequency tables and predictor tables must hold 1000 Genomes genomes and the 300 causal variants only;
  - DeepRare free-text answers in the baselines;
  - any genome, population or group outside the paper's 260 genomes (data/genomes.tsv).
  - genome counts that include the left-out group (146 HGDP, 266 in all).

    uv run python tools/sanitize_release.py
"""

from __future__ import annotations

import gzip
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
TEXT_PATTERNS = {
    "absolute user path": re.compile(r"/(Users|home)/[A-Za-z0-9_.-]+/"),
    "API key": re.compile(r"sk-ant-[A-Za-z0-9_-]{8,}|AKIA[0-9A-Z]{16}|ghp_[A-Za-z0-9]{20,}|-----BEGIN [A-Z ]*PRIVATE KEY"),
    "e-mail address": re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[A-Za-z]{2,}"),
    "cluster identifier": re.compile(r"tki_agpdev|#SBATCH|login-node"),
    # genome counts that include the group this release leaves out (research repository: 146 HGDP, 266 in all)
    "count outside the release": re.compile(r"\b(146|266) (HGDP )?genomes\b"),
}
EMAIL_ALLOWED = {"noreply@anthropic.com"}            # commit trailers are not files; kept for completeness
LICENCE_TEXTS = {"LICENSE", "LICENSE-DATA"}
DEEPRARE_COLUMNS = {"gene", "genome_id", "population", "cohort", "rule", "rank_strict", "rank_lenient", "answered"}
RESTRICTED_COLUMNS = re.compile(r"REVEL|ClinPred|BayesDel|dbNSFP", re.I)
ROLES = {"comparison", "represented", "absent", "control"}


def published_files() -> list[Path]:
    """Files git would publish: tracked plus untracked-but-not-ignored. Outside a git checkout (an unpacked archive),
    every file except the folders .gitignore leaves out."""
    run = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--show-toplevel"], capture_output=True, text=True)
    if run.returncode == 0 and Path(run.stdout.strip()).resolve() == ROOT.resolve():
        out = subprocess.run(["git", "-C", str(ROOT), "ls-files", "--cached", "--others", "--exclude-standard"],
                             capture_output=True, text=True, check=True).stdout.split("\n")
        return [ROOT / p for p in out if p and (ROOT / p).is_file()]
    skip = {"work", "results", ".venv", ".git", ".pytest_cache", "__pycache__", ".ruff_cache"}
    return [p for p in ROOT.rglob("*") if p.is_file() and not skip & set(p.relative_to(ROOT).parts)]


def main() -> int:
    problems: list[str] = []
    files = published_files()
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        if p.name == ".env":
            problems.append(f"{rel}: secrets file")
        if p.suffix in {".gz", ".parquet", ".tbi", ".png", ".pdf"} or rel in LICENCE_TEXTS or rel.startswith("tools/sanitize"):
            continue
        try:
            text = p.read_text()
        except UnicodeDecodeError:
            continue
        for name, rx in TEXT_PATTERNS.items():
            for m in rx.finditer(text):
                if name == "e-mail address" and m.group(0) in EMAIL_ALLOWED:
                    continue
                problems.append(f"{rel}: {name} ({m.group(0)[:40]})")

    data = ROOT / "data"
    genomes = pd.read_csv(data / "genomes.tsv", sep="\t", dtype=str)
    g1000 = set(genomes[genomes.cohort == "1000G"].genome_id)
    diseases = pd.read_csv(data / "diseases.tsv", sep="\t", dtype=str)
    for p in [x for x in files if x.is_relative_to(data)]:
        rel = p.relative_to(ROOT).as_posix()
        if p.suffix == ".tsv" or p.name.endswith(".tsv.gz"):
            opener = gzip.open if p.suffix == ".gz" else open
            with opener(p, "rt") as h:
                header = h.readline()
            if RESTRICTED_COLUMNS.search(header) and "source_data" not in rel:
                problems.append(f"{rel}: dbNSFP-derived column in header")
            if "baselines/deeprare" in rel and set(header.rstrip("\n").split("\t")) - DEEPRARE_COLUMNS:
                problems.append(f"{rel}: columns beyond ranks (DeepRare free text is not released)")
        if p.suffix == ".parquet":
            cols = pq.read_schema(p).names
            if any(RESTRICTED_COLUMNS.search(c) for c in cols):
                problems.append(f"{rel}: dbNSFP-derived column")
            ids = set(pq.read_table(p, columns=["background_id"]).column(0).to_pandas().astype(str).unique())
            if not ids <= g1000:
                problems.append(f"{rel}: frequency rows of genomes other than 1000 Genomes ({sorted(ids - g1000)[:3]})")
    present = {p.name.removesuffix(".tsv.gz") for p in (data / "genomes_1000g").glob("*.tsv.gz")}
    if not present <= g1000:
        problems.append(f"data/genomes_1000g: non-1000 Genomes genome files {sorted(present - g1000)[:3]}")
    extra = [p for p in data.rglob("*") if p.is_file() and re.search(r"HGDP\d+", p.name)]
    problems += [f"{p.relative_to(ROOT)}: HGDP genome file" for p in extra]
    am = pd.read_csv(data / "predictors/alphamissense.tsv", sep="\t", usecols=["variant_key"]).variant_key
    keys = set(diseases.variant_key)
    for f in (data / "genomes_1000g").glob("*.tsv.gz"):
        with gzip.open(f, "rt") as h:
            keys |= {"{}:{}:{}:{}".format(*(l.split("\t")[i] for i in (0, 1, 3, 4))) for l in h}
    if not set(am) <= keys:
        problems.append("data/predictors/alphamissense.tsv: variants outside the 1000 Genomes genomes and causal variants")

    # Only the paper's 260 genomes: four roles, and no population, group or genome outside the manifest anywhere in data/.
    if len(genomes) != 260 or set(genomes.role) != ROLES:
        problems.append(f"data/genomes.tsv: {len(genomes)} genomes with roles {sorted(set(genomes.role))}; expected 260 "
                        f"with roles {sorted(ROLES)}")
    allowed = set(genomes.population) | {"HYRI+HAN+FRA", "", "none"}     # plus the pooled controls, or no reference
    for p in [x for x in files if x.is_relative_to(data) and (x.suffix == ".tsv" or x.name.endswith(".tsv.gz"))]:
        tab = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
        for c in ("population", "group", "reference"):
            if c in tab and (bad := set(tab[c]) - allowed):
                problems.append(f"{p.relative_to(ROOT)}: {c} values outside the genome manifest {sorted(bad)[:5]}")
        if "genome_id" in tab and (bad := set(tab.genome_id) - set(genomes.genome_id)):
            problems.append(f"{p.relative_to(ROOT)}: genomes outside the manifest {sorted(bad)[:3]}")
    hg = set(genomes[genomes.cohort == "HGDP"].sample_id)
    if set((data / "hgdp/samples.txt").read_text().split()) != hg:
        problems.append("data/hgdp/samples.txt: differs from the HGDP genomes of the manifest")

    for msg in problems:
        print(msg)
    if problems:
        print(f"SANITIZE_CHECK_FAIL ({len(problems)})")
        return 1
    print(f"{len(files)} files checked\nSANITIZE_CHECK_PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
