#!/usr/bin/env python3
"""Run LIRICAL on built cases as the paper did, and write a results file for scripts/score.py.

The paper's settings: LIRICAL 2.4.1 in phenopacket mode with the case's candidate VCF (genotype-aware, hg38), its
data directory from `lirical download` with the Human Phenotype Ontology files (hp.json, phenotype.hpoa) replaced by
release 2026-06-23, and the Exomiser 2406 hg38 data for its variant frequencies and pathogenicity. LIRICAL applies its
own frequency factor from those data, which cannot be switched off. The gene rank is the rank of the first disease
associated with the causal gene. Raw output is parsed and deleted.

Needs Java 21, the LIRICAL 2.4.1 jar, its data directory and the Exomiser 2406_hg38 folder. Check them against the
paper's with `shasum -a 256 -c configs/tools/paper_tool_data.sha256` (see scripts/runners/exomiser.py).

    uv run python scripts/runners/lirical.py --cases work/demo --jar <lirical-cli-2.4.1.jar> \\
        --data <lirical data directory> --exomiser-hg38 <.../2406_hg38> --out work/demo/lirical.tsv

Output columns: case_id, rank (the causal gene's rank; empty if not ranked), n_rows, exit_code. Resumable; a run that
fails is not written, so running again retries it.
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
from equip_rd.tool_output import entrez_ids, lirical_gene_rank  # noqa: E402

COLUMNS = ["case_id", "rank", "n_rows", "exit_code"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cases", required=True, help="folder written by scripts/build_cases.py")
    ap.add_argument("--jar", required=True, help="lirical-cli-2.4.1.jar")
    ap.add_argument("--data", required=True, help="LIRICAL data directory (hp.json, phenotype.hpoa, hgnc, *.ser)")
    ap.add_argument("--exomiser-hg38", required=True, help="the Exomiser 2406_hg38 folder")
    ap.add_argument("--java", default="java")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()

    cases_dir = Path(a.cases).resolve()
    data = Path(a.data).resolve()
    cases = pd.read_csv(cases_dir / "cases.tsv", sep="\t", dtype=str, keep_default_na=False)
    cases = cases[cases.case_id != ""].drop_duplicates("case_id")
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
    entrez = entrez_ids(data / "hgnc_complete_set.txt")
    missing = sorted(set(todo.gene) - set(entrez))
    if missing:
        raise SystemExit(f"genes without an NCBIGene identifier in {data / 'hgnc_complete_set.txt'}: {missing}")
    print(f"{len(todo)} LIRICAL runs ({len(done)} already done)", flush=True)

    with tempfile.TemporaryDirectory(prefix="equip_lirical_") as tmp_s:
        tmp = Path(tmp_s)

        def one(r):
            wd = tmp / r.case_id
            rc = subprocess.run([a.java, "-jar", a.jar, "phenopacket", "-p", str(cases_dir / r.phenopacket),
                                 "-d", str(data), "-o", str(wd), "-x", "lirical", "-f", "tsv",
                                 "--vcf", str(cases_dir / r.vcf), "--assembly", "hg38", "-ed38", a.exomiser_hg38],
                                capture_output=True, text=True)
            tsv = wd / "lirical.tsv"
            rank, n = lirical_gene_rank(tsv, entrez[r.gene]) if tsv.exists() else (None, 0)
            shutil.rmtree(wd, ignore_errors=True)
            if rc.returncode and not n:          # a failed run is not a miss: left out, so a rerun retries it
                print(f"  {r.case_id}: LIRICAL exit {rc.returncode}: {rc.stderr.strip()[-300:]}", file=sys.stderr)
                return None
            return [r.case_id, rank, n, rc.returncode]

        rows, failed = [], 0
        with ThreadPoolExecutor(a.workers) as ex:
            for k, row in enumerate(ex.map(one, list(todo.itertuples(index=False))), 1):
                if row is None:
                    failed += 1
                else:
                    rows.append(row)
                if k % 50 == 0 or k == len(todo):
                    pd.DataFrame(rows, columns=COLUMNS).astype({"rank": "Int64"}).to_csv(
                        out, sep="\t", index=False, header=False, mode="a")
                    rows = []
                    print(f"  {k}/{len(todo)} cases", flush=True)
    res = pd.read_csv(out, sep="\t")
    print(f"{out}: {len(res)} cases, {int(res['rank'].isna().sum())} with the causal gene not ranked; "
          f"{failed} failed runs left out (run again to retry)")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
