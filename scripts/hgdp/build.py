#!/usr/bin/env python3
"""Turn the extracted HGDP genomes into the benchmark's genome files and frequency decisions, then check them.

  work/hgdp/genomes/<genome_id>.tsv.gz   coding SNVs per genome (same format as data/genomes_1000g)
  work/hgdp/frequency/<chrom>.parquet    gnomAD v4.1 decisions per genome x SNV x rule (same format as data/frequency_1000g)

Frequencies come from the slim gnomAD v4.1 exome tables (scripts/hgdp/fetch.sh), read with the paper's lookup
(equip_rd.gnomad_panel, copied from research_code/scripts/run_layer1.py) and decided by the paper's rules
(equip_rd.it3_filter). HGDP genomes are not in gnomAD, so no leave-self-out arm is written.
Every genome is then compared with data/hgdp/expected_rebuild.tsv (checksums of the files the paper used).

    uv run python scripts/hgdp/build.py [--workers 3]
"""

from __future__ import annotations

import argparse
import gzip
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd import digest, kit  # noqa: E402
from equip_rd import frequency as fq  # noqa: E402
from equip_rd.config import iteration3, load_poc_config  # noqa: E402
from equip_rd.gnomad_panel import annotate_from_panel, fafmax_lookup  # noqa: E402
from equip_rd.it3_filter import decide  # noqa: E402
from equip_rd.variants import is_snv, variant_key  # noqa: E402

WORK = ROOT / "work/hgdp"
CACHE, GENOMES, FREQ = WORK / "cache", WORK / "genomes", WORK / "frequency"
SLIM = WORK / "downloads/gnomad_slim"
BCFTOOLS = os.environ.get("BCFTOOLS", "bcftools")


def alt_count(cell: str) -> int:
    return sum(1 for a in cell.replace("|", "/").split("/") if a not in {"0", ".", ""})


def genome_file(args: tuple[str, str]) -> str:
    """All SNV records one genome carries, over the 22 autosomes (format of data/genomes_1000g)."""
    genome_id, sample = args
    dst = GENOMES / f"{genome_id}.tsv.gz"
    if dst.exists():
        return genome_id
    lines = []
    for c in kit.CONTIGS:
        q = subprocess.run([BCFTOOLS, "query", "-s", sample, "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n",
                            str(CACHE / f"backgrounds.{c}.coding.vcf.gz")], capture_output=True, text=True, check=True).stdout
        for line in q.splitlines():
            ch, p, i, r, a, gt = line.split("\t")
            if len(r) == 1 and len(a) == 1 and any(x not in {"0", ".", ""} for x in gt.replace("|", "/").split("/")):
                lines.append(line + "\n")
    tmp = dst.with_suffix(".tmp")
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as h:
        h.write("".join(lines).encode())
    tmp.rename(dst)
    return genome_id


def frequency_contig(args: tuple) -> str:
    """Decisions for every SNV the genomes carry on one contig (as research_code/scripts/it3/frequency_tables.py)."""
    contig, background_of = args
    dst = FREQ / f"{contig}.parquet"
    if dst.exists():
        return contig
    cfg_all, cfg = load_poc_config(ROOT), iteration3()
    gpol, pol = fq.GroupMaxPolicy.from_config(cfg_all), fq.MissingnessPolicy.all_from_config(cfg_all)[0]
    cache = CACHE / f"backgrounds.{contig}.coding.vcf.gz"
    samples = subprocess.run([BCFTOOLS, "query", "-l", str(cache)], capture_output=True, text=True, check=True).stdout.split()
    q = subprocess.run([BCFTOOLS, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(cache)],
                       capture_output=True, text=True, check=True).stdout
    sites = []
    for line in q.splitlines():
        c, p, r, a, *gts = line.split("\t")
        if len(gts) != len(samples) or not is_snv(r, a):
            continue
        carriers = [(samples[i], alt_count(g)) for i, g in enumerate(gts) if alt_count(g) >= 1 and samples[i] in background_of]
        if carriers:
            sites.append((c, int(p), r, a, carriers))
    panel = SLIM / f"gnomad.exomes.v4.1.{contig}.slim.vcf.gz"
    work = FREQ / f"_work_{contig}"
    work.mkdir(parents=True, exist_ok=True)
    pos = [(c, p) for c, p, *_ in sites]
    ann = annotate_from_panel(panel, pos, cfg_all, work, BCFTOOLS)
    faf = fafmax_lookup(panel, pos, work, BCFTOOLS)
    rows = []
    for c, p, r, a, carriers in sites:
        key = variant_key(c, p, r, a)
        an = ann.get(key, fq.FrequencyAnnotation.absent())
        dec = {rule: decide(an, rule, gpol, pol, fafmax=faf.get(key)) for rule in cfg["frequency_rules"]}
        for sample, n in carriers:
            for rule in cfg["frequency_rules"]:
                d = dec[rule]
                rows.append((background_of[sample], c, p, r, a, n, rule, False, d.status, d.action, d.af))
    df = pd.DataFrame(rows, columns=["background_id", "chrom", "pos", "ref", "alt", "alt_count", "rule", "lso",
                                     "status", "action", "af"])
    for col in ("background_id", "chrom", "ref", "alt", "rule", "status", "action"):
        df[col] = df[col].astype("category")
    df.to_parquet(dst.with_suffix(".tmp"), index=False, compression="zstd")
    dst.with_suffix(".tmp").rename(dst)
    for f in work.iterdir():
        f.unlink()
    work.rmdir()
    return contig


def check() -> int:
    exp = pd.read_csv(ROOT / "data/hgdp/expected_rebuild.tsv", sep="\t", dtype=str).set_index("genome_id")
    freq = pd.concat([pd.read_parquet(p) for p in sorted(FREQ.glob("chr*.parquet"))])
    freq = freq.astype({c: str for c in ("background_id", "chrom", "ref", "alt", "rule", "status", "action")})
    by_genome = dict(tuple(freq.groupby("background_id", sort=False)))
    bad = []
    for g, e in exp.iterrows():
        lines = kit.gz_lines(GENOMES / f"{g}.tsv.gz")
        f = by_genome.get(g, freq.iloc[:0])
        if digest.snv_digest(lines) != e.sha256_snvs or digest.frequency_digest(f) != e.sha256_frequency:
            bad.append(g)
    print(f"{len(exp) - len(bad)}/{len(exp)} HGDP genomes identical to the paper's (variants and frequency decisions)")
    if bad:
        print("differing: " + ", ".join(bad[:10]))
        return 1
    print("HGDP_REBUILD_PASS")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()
    if not a.check_only:
        g = kit.genomes()
        g = g[g.cohort == "HGDP"]
        background_of = dict(zip(g.sample_id, g.genome_id))
        GENOMES.mkdir(parents=True, exist_ok=True); FREQ.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(a.workers) as ex:
            for gid in ex.map(genome_file, list(zip(g.genome_id, g.sample_id))):
                pass
            print(f"genome files: {len(g)} in {GENOMES}", flush=True)
            for contig in ex.map(frequency_contig, [(c, background_of) for c in kit.CONTIGS]):
                print(f"  frequency {contig}", flush=True)
    return check()


if __name__ == "__main__":
    raise SystemExit(main())
