#!/usr/bin/env python3
"""Run Exomiser on built cases as the paper did, and write a results file for scripts/score.py.

The paper's settings: Exomiser 15.1.0 with data release 2406 (hg38 and phenotype), the analysis files in
configs/tools/ (no frequency sources, so the benchmark's own filter is the only frequency treatment; REVEL and MVP
pathogenicity; the disease's inheritance mode), and the ClinVar whitelist switched off. Runs are grouped into batches,
one Java process per batch; raw output is parsed into the causal gene's rank and deleted (--keep-raw keeps it).

Needs Java 21, the Exomiser 15.1.0 command-line jar and its 2406 data (hg38 and phenotype). Check your data against
the paper's with `shasum -a 256 -c configs/tools/paper_tool_data.sha256` run in the folder that holds them: other
data releases give other ranks, and newer ones may contain the causal variants (see docs/ADDING_A_METHOD.md).

    uv run python scripts/build_cases.py --genes FBN1 CFTR --genomes CEU_NA06984 YRI_NA18486 --out work/demo
    uv run python scripts/runners/exomiser.py --cases work/demo --jar <exomiser-cli-15.1.0.jar> \\
        --data <folder with 2406_hg38 and 2406_phenotype> --out work/demo/exomiser.tsv
    uv run python scripts/score.py --results work/demo/exomiser.tsv --cases work/demo/cases.tsv --name Exomiser ...

Output columns: case_id, rank (the causal gene's rank; empty if not ranked), variant_rank, n_rows, exit_code.
Resumable: cases already in --out are skipped.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd import kit  # noqa: E402
from equip_rd.tool_output import exomiser_ranks  # noqa: E402

DATA_VERSION = "2406"
COLUMNS = ["case_id", "rank", "variant_rank", "n_rows", "exit_code"]


def properties(dest: Path, data_dir: Path) -> Path:
    """As the paper: data release pinned for every resource (Exomiser 15.1.0 otherwise defaults the ClinVar data to a
    newer release) and the ClinVar whitelist explicitly off (it defaults to on, which would rank a whitelisted causal
    variant first whatever the phenotype or the frequency rule)."""
    dest.write_text("\n".join([
        f"exomiser.data-directory={data_dir}",
        f"exomiser.hg38.data-version={DATA_VERSION}",
        f"exomiser.hg38.clin-var-data-version={DATA_VERSION}",
        f"exomiser.phenotype.data-version={DATA_VERSION}",
        "exomiser.hg38.use-clinvar-white-list=false",
    ]) + "\n")
    return dest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cases", required=True, help="folder written by scripts/build_cases.py")
    ap.add_argument("--jar", required=True, help="exomiser-cli-15.1.0.jar")
    ap.add_argument("--data", required=True, help="folder holding 2406_hg38 and 2406_phenotype")
    ap.add_argument("--java", default="java")
    ap.add_argument("--out", required=True)
    ap.add_argument("--jvms", type=int, default=2, help="batches run at once (each needs --memory)")
    ap.add_argument("--memory", default="6g")
    ap.add_argument("--chunk", type=int, default=250, help="cases per batch")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--keep-raw", default=None, help="folder to keep Exomiser's TSV output in")
    a = ap.parse_args()

    cases_dir = Path(a.cases).resolve()
    data_dir = Path(a.data).resolve()
    for sub in (f"{DATA_VERSION}_hg38", f"{DATA_VERSION}_phenotype"):
        if not (data_dir / sub).is_dir():
            raise SystemExit(f"{data_dir / sub} not found: --data must hold the Exomiser {DATA_VERSION} data")
    cases = pd.read_csv(cases_dir / "cases.tsv", sep="\t", dtype=str, keep_default_na=False)
    cases = cases[cases.case_id != ""].drop_duplicates("case_id")         # a filtered causal variant: nothing to run
    inheritance = kit.diseases().set_index("gene").inheritance
    causal = kit.diseases().set_index("gene").variant_key
    out = Path(a.out)
    done = set(pd.read_csv(out, sep="\t", dtype=str).case_id) if out.exists() else set()
    todo = cases[~cases.case_id.isin(done)]
    if a.limit:
        todo = todo.head(a.limit)
    if not len(todo):
        print(f"nothing to run ({len(done)} cases already in {out})")
        return 0
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("\t".join(COLUMNS) + "\n")
    keep = Path(a.keep_raw) if a.keep_raw else None
    if keep:
        keep.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="equip_exomiser_") as tmp_s:
        tmp = Path(tmp_s)
        props = properties(tmp / "application.properties", data_dir)
        analysis = {label: ROOT / "configs/tools" / f"exomiser_analysis_{label}.yml"
                    for label in ("autosomal_dominant", "autosomal_recessive")}
        chunks = [todo.iloc[i:i + a.chunk] for i in range(0, len(todo), a.chunk)]
        print(f"{len(todo)} cases in {len(chunks)} batches ({len(done)} already done)", flush=True)

        def run(item):
            i, ch = item
            wd = tmp / f"b{i:05d}"
            wd.mkdir()
            lines = [f"--sample {cases_dir / r.phenopacket} --vcf {cases_dir / r.vcf} --assembly GRCh38 "
                     f"--analysis {analysis[inheritance[r.gene]]} --output-directory {wd} --output-filename {r.case_id} "
                     f"--output-format TSV_VARIANT" for r in ch.itertuples()]
            (wd / "batch.txt").write_text("\n".join(lines) + "\n")
            rc = subprocess.run([a.java, f"-Xmx{a.memory}", f"-Dspring.config.location={props}", "-jar", a.jar,
                                 "batch", str(wd / "batch.txt")], capture_output=True, text=True)
            rows = []
            for r in ch.itertuples():
                tsv = wd / f"{r.case_id}.variants.tsv"
                g, v, n = exomiser_ranks(tsv, causal[r.gene]) if tsv.exists() else (None, None, 0)
                rows.append([r.case_id, g, v, n, rc.returncode])
                if keep and tsv.exists():
                    shutil.copy(tsv, keep / tsv.name)
            shutil.rmtree(wd)
            if rc.returncode and not any(row[3] for row in rows):
                raise SystemExit(f"batch {i} failed (exit {rc.returncode}): {rc.stderr[-600:]}")
            return rows

        n_done = 0
        with ThreadPoolExecutor(a.jvms) as ex:
            for rows in ex.map(run, enumerate(chunks)):
                pd.DataFrame(rows, columns=COLUMNS).astype({"rank": "Int64", "variant_rank": "Int64"}).to_csv(
                    out, sep="\t", index=False, header=False, mode="a")
                n_done += len(rows)
                print(f"  {n_done}/{len(todo)} cases", flush=True)
    res = pd.read_csv(out, sep="\t")
    print(f"{out}: {len(res)} cases, {int(res['rank'].isna().sum())} with the causal gene not ranked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
