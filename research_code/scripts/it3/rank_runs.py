#!/usr/bin/env python3
"""Rank a work package with Exomiser `batch` mode; keep only compact aggregates.

Reads <wp>/unique_runs.tsv (from make_runs.py). Runs are split into chunks; each chunk is one
long-lived Exomiser JVM (`batch`); up to --jvms chunks run concurrently. Every output TSV is parsed
immediately into one aggregate row (causal gene/variant ranks and scores, ranked-variant count) and
deleted, except a deterministic ~1% audit sample (kept, sha256-listed). Resumable: finished run
hashes are read back from <wp>/results/*.parquet.

Output: <wp>/results/part-<chunk>.parquet  + <wp>/audit/<hash>.variants.tsv (sample)
"""
from __future__ import annotations
import argparse, hashlib, json, os, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import importlib.util
spec = importlib.util.spec_from_file_location("run_exomiser", ROOT / "scripts/run_exomiser.py")
rx = importlib.util.module_from_spec(spec); spec.loader.exec_module(rx)
from equip_rd.ranking import causal_rank_from_output, read_exomiser_variants_tsv  # noqa: E402
from equip_rd.config import iteration3  # noqa: E402

def pheno_rank(tsv: Path, gene: str):
    """Competition rank of ``gene`` among the run's genes by EXOMISER_GENE_PHENO_SCORE alone
    (the phenotype-only reference), and the number of genes. None when the gene is absent."""
    seen = {}
    for r in read_exomiser_variants_tsv(tsv):
        g = r.get("GENE_SYMBOL"); v = r.get("EXOMISER_GENE_PHENO_SCORE", "")
        if g and g not in seen and v not in ("", "NA"):
            seen[g] = float(v)
    if gene not in seen:
        return None, len(seen)
    return 1 + sum(1 for x in seen.values() if round(x, 4) > round(seen[gene], 4)), len(seen)

def free_gib(path: Path) -> float:
    s = os.statvfs(path); return s.f_bavail * s.f_frsize / 2**30

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--wp", required=True); ap.add_argument("--jvms", type=int, default=4)
    ap.add_argument("--chunk", type=int, default=250); ap.add_argument("--pathogenicity-sources", nargs="*", default=["REVEL", "MVP"])
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--shard", default=None, help="I/N: run only rows I, I+N, I+2N ... (Slurm array task I of N)")
    a = ap.parse_args()
    wp = Path(a.wp); res = wp / "results"; res.mkdir(exist_ok=True); (wp / "audit").mkdir(exist_ok=True)
    cfg = iteration3(); floor = float(cfg["operations"]["disk_floor_gib"]); frac = float(cfg["operations"]["raw_output_audit_fraction"])
    # Locations come from the environment on HPC; the defaults are the laptop layout.
    jar = Path(os.environ.get("EQUIP_EXOMISER_JAR", ROOT / "data/interim/exomiser/exomiser-cli-15.1.0/exomiser-cli-15.1.0.jar"))
    data = Path(os.environ.get("EQUIP_EXOMISER_DATA", ROOT / "data/interim/exomiser"))
    java = os.environ.get("EQUIP_JAVA", str(Path.home() / "miniforge3/envs/equip-rd-tools/lib/jvm/bin/java"))
    props = rx.write_properties(wp / f"application.{os.getpid()}.properties" if a.shard else wp / "application.properties", data, "2406", False)
    runs = pd.read_csv(wp / "unique_runs.tsv", sep="\t", dtype=str)
    done = set()
    for p in res.glob("part-*.parquet"):
        done |= set(pd.read_parquet(p, columns=["run_hash"]).run_hash)
    runs = runs[~runs.run_hash.isin(done)]
    shard_tag = "s0"
    if a.shard:
        i, n = (int(x) for x in a.shard.split("/")); shard_tag = f"s{i}"
        runs = runs.iloc[i::n]
    if a.limit: runs = runs.head(a.limit)
    analyses = {}
    for modes in runs.modes.unique():
        yml = wp / "analyses" / f"{hashlib.sha256(modes.encode()).hexdigest()[:8]}.yml"; yml.parent.mkdir(exist_ok=True)
        if not yml.exists():
            rx.write_analysis(yml, a.pathogenicity_sources, tuple(modes.split("|")))
        analyses[modes] = yml
    chunks = [runs.iloc[i:i + a.chunk] for i in range(0, len(runs), a.chunk)]
    print(f"{len(runs)} analyses to run in {len(chunks)} chunks ({len(done)} already done)", flush=True)
    t0 = time.time()

    def do(i_chunk):
        i, ch = i_chunk
        if free_gib(wp) < floor: raise SystemExit(f"free disk below {floor} GiB")
        out = wp / "tmp" / f"{shard_tag}c{i:05d}"; out.mkdir(parents=True, exist_ok=True)
        lines = [f"--sample {wp / r.phenopacket} --vcf {wp / r.vcf} --assembly GRCh38 --analysis {analyses[r.modes]} "
                 f"--output-directory {out} --output-filename {r.run_hash} --output-format TSV_VARIANT" for r in ch.itertuples()]
        (out / "batch.txt").write_text("\n".join(lines) + "\n")
        rc = subprocess.run([java, "-Xmx6g", f"-Dspring.config.location={props}", "-jar", str(jar), "batch", str(out / "batch.txt")],
                            capture_output=True, text=True)
        rows = []
        for r in ch.itertuples():
            tsv = out / f"{r.run_hash}.variants.tsv"
            cr = causal_rank_from_output(tsv if tsv.exists() else None, r.causal_key, r.background_id, "it3")
            pr, ng = pheno_rank(tsv, r.gene) if tsv.exists() else (None, 0)
            rows.append(dict(run_hash=r.run_hash, found=int(cr.found), pheno_rank_gene=pr, n_genes=ng, gene_rank=cr.gene_rank, n_tied_at_gene_rank=cr.n_tied_at_gene_rank,
                             variant_rank_best=cr.variant_rank_best, variant_rank_worst=cr.variant_rank_worst,
                             exomiser_score=cr.exomiser_score, phenotype_score=cr.phenotype_score, variant_score=cr.variant_score,
                             n_variants_ranked=cr.n_variants_ranked, exit_code=rc.returncode))
            if tsv.exists() and int(r.run_hash[:6], 16) % 10000 < frac * 10000:
                shutil.copy(tsv, wp / "audit" / tsv.name)
        shutil.rmtree(out)
        df = pd.DataFrame(rows)
        if (df.found == 0).all() and len(df) and rc.returncode:  # whole chunk failed: surface, do not record
            raise SystemExit(f"chunk {i} failed (exit {rc.returncode}): {rc.stderr[-400:]}")
        df.to_parquet(res / f"part-{shard_tag}-{i:05d}-{int(time.time())}.parquet", index=False)
        print(f"chunk {i}: {len(df)} done, {int((df.found == 0).sum())} not found | {time.time() - t0:.0f}s", flush=True)

    with ThreadPoolExecutor(a.jvms) as ex:
        list(ex.map(do, enumerate(chunks)))
    if not a.shard:
        shutil.rmtree(wp / "tmp", ignore_errors=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
