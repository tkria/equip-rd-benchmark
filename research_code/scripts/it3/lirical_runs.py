#!/usr/bin/env python3
"""Run LIRICAL 2.4.1 on a work package and keep only the causal gene's rank.

Input: <wp>/unique_runs.tsv (from make_runs.py), <wp>/vcfs, <wp>/cases (ranker phenopackets).
For every run: LIRICAL phenopacket mode with the run's candidate VCF (genotype-aware), then the rank
of the first disease whose associated gene is the causal gene (gene-level rank across tools; a
disease-ranking tool is credited at the first disease linked to the spiked gene, no 1:1 assumption).
--phenotype-only runs one phenotype-only analysis per gene instead (no VCF; background-invariant),
the within-tool negative control.

Environment: LIRICAL_JAR, LIRICAL_DATA (data dir with hp.json, phenotype.hpoa, hgnc, *.ser),
EQUIP_EXOMISER_DATA (dir containing 2406_hg38), EQUIP_JAVA. Defaults = laptop layout.
Output: <wp>/lirical_results/part-<shard>-<time>.parquet  (run_hash, gene_rank_lirical, n_rows, found, exit_code)
Resumable per run hash.
"""
from __future__ import annotations
import argparse, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def parse_rank(tsv: Path, entrez: str, disease_genes: dict[str, set[str]] | None = None) -> tuple[int | None, int]:
    """Rank of the first disease linked to ``entrez``. Genotype-aware output carries the gene in column 7 (f[6]); the
    phenotype-only output has no gene column, so the link comes from ``disease_genes`` (OMIM curie -> Entrez ids)."""
    best, n = None, 0
    with tsv.open() as h:
        header = None
        for line in h:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            n += 1
            if best is None:
                hit = (entrez in disease_genes.get(f[2], ())) if disease_genes is not None else (len(f) > 6 and f[6] == entrez)
                if hit:
                    best = int(f[0].replace(",", ""))
    return best, n


def load_disease_genes(ldata: Path) -> dict[str, set[str]]:
    """OMIM phenotype -> gene links from the mim2gene_medgen file shipped in the LIRICAL data directory."""
    out: dict[str, set[str]] = {}
    for line in (ldata / "mim2gene_medgen").read_text().splitlines():
        if line.startswith("#"):
            continue
        mim, gid, typ = line.split("\t")[:3]
        if typ == "phenotype" and gid not in ("-", ""):
            out.setdefault(f"OMIM:{mim}", set()).add(f"NCBIGene:{gid}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--wp", required=True); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--shard", default=None); ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--phenotype-only", action="store_true")
    ap.add_argument("--rule", default=None, help="restrict to runs whose rule is this (needs runs.tsv)")
    ap.add_argument("--bg-per-pop", type=int, default=None,
                    help="with --rule: keep only the first N backgrounds per population by sorted sample id (needs runs.tsv)")
    a = ap.parse_args()
    wp = Path(a.wp)
    jar = Path(os.environ.get("LIRICAL_JAR", ROOT / "data/tools_it3/lirical-cli-2.4.1/lirical-cli-2.4.1.jar"))
    ldata = Path(os.environ.get("LIRICAL_DATA", ROOT / "data/tools_it3/lirical-cli-2.4.1/data"))
    ex = Path(os.environ.get("EQUIP_EXOMISER_DATA", ROOT / "data/interim/exomiser")) / "2406_hg38"
    java = os.environ.get("EQUIP_JAVA", str(Path.home() / "miniforge3/envs/equip-rd-tools/lib/jvm/bin/java"))
    res = wp / ("lirical_pheno_results" if a.phenotype_only else "lirical_results"); res.mkdir(exist_ok=True)
    runs = pd.read_csv(wp / "unique_runs.tsv", sep="\t", dtype=str)
    if a.rule and (wp / "runs.tsv").exists():
        rt = pd.read_csv(wp / "runs.tsv", sep="\t", dtype=str).query("rule == @a.rule")
        if a.bg_per_pop:
            first = (rt[["population", "sample_id"]].drop_duplicates().sort_values(["population", "sample_id"])
                     .groupby("population").head(a.bg_per_pop))
            rt = rt.merge(first, on=["population", "sample_id"])
        runs = runs[runs.run_hash.isin(set(rt.run_hash))]
    if a.phenotype_only:
        runs = runs.drop_duplicates("gene")
    done = set()
    for p in res.glob("part-*.parquet"):
        done |= set(pd.read_parquet(p, columns=["run_hash"]).run_hash)
    runs = runs[~runs.run_hash.isin(done)]
    if a.shard:
        i, n = (int(x) for x in a.shard.split("/")); runs = runs.iloc[i::n]
    if a.limit:
        runs = runs.head(a.limit)
    hg = pd.read_csv(ldata / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "entrez_id"], dtype=str, low_memory=False).dropna()
    entrez = {r.symbol: f"NCBIGene:{r.entrez_id.split('.')[0]}" for r in hg.itertuples()}
    dis_genes = load_disease_genes(ldata) if a.phenotype_only else None
    tmp = wp / "lirical_tmp" / f"{os.getpid()}"; tmp.mkdir(parents=True, exist_ok=True)
    print(f"{len(runs)} LIRICAL runs ({'phenotype-only' if a.phenotype_only else 'genotype-aware'})", flush=True)
    t0 = time.time()

    def one(r):
        out = tmp / r.run_hash
        cmd = [java, "-jar", str(jar), "phenopacket", "-p", str(wp / r.phenopacket), "-d", str(ldata),
               "-o", str(out), "-x", "lirical", "-f", "tsv"]
        if not a.phenotype_only:
            cmd += ["--vcf", str(wp / r.vcf), "--assembly", "hg38", "-ed38", str(ex)]
        rc = subprocess.run(cmd, capture_output=True, text=True)
        tsv = out / "lirical.tsv"
        rank, n = (parse_rank(tsv, entrez.get(r.gene, ""), dis_genes) if tsv.exists() else (None, 0))
        shutil.rmtree(out, ignore_errors=True)
        return dict(run_hash=r.run_hash, gene=r.gene, gene_rank_lirical=rank, n_rows=n, found=int(rank is not None), exit_code=rc.returncode)

    rows = []
    with ThreadPoolExecutor(a.workers) as ex_:
        for k, row in enumerate(ex_.map(one, list(runs.itertuples(index=False)))):
            rows.append(row)
            if (k + 1) % 100 == 0:
                print(f"{k + 1}/{len(runs)} {time.time() - t0:.0f}s", flush=True)
                pd.DataFrame(rows).to_parquet(res / f"part-{a.shard.replace('/', 'of') if a.shard else 's0'}-chk.parquet", index=False)
    df = pd.DataFrame(rows)
    (res / f"part-{a.shard.replace('/', 'of') if a.shard else 's0'}-chk.parquet").unlink(missing_ok=True)
    if len(df):
        df.to_parquet(res / f"part-{a.shard.replace('/', 'of') if a.shard else 's0'}-{int(time.time())}.parquet", index=False)
    shutil.rmtree(tmp, ignore_errors=True)
    bad = int((df.exit_code != 0).sum()) if len(df) else 0
    print(f"done {len(df)} runs; {bad} non-zero exits; {int((df.found == 0).sum()) if len(df) else 0} causal gene not found")
    return 1 if bad == len(df) and len(df) else 0


if __name__ == "__main__":
    raise SystemExit(main())
