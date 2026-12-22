"""Per-run candidate VCFs for the ranking tools, built from per-background record stores.

A background's carried SNV records (CHROM POS ID REF ALT and its GT, INFO stripped exactly as the
frozen ``run_layer1 --write-candidate-vcfs`` strips it) are extracted once into a record store.
A run's VCF = the store's records whose key is a candidate under the run's condition, plus the
spiked causal record when the causal allele survives the condition — the same object the frozen
pipeline hands Exomiser, built in milliseconds instead of re-reading the cohort cache.
"""

from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import pysam

HEADER_FIXED = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
]


def build_store(cache_dir: Path, sample_id: str, contigs: list[str], out: Path, bcftools: str = "bcftools") -> int:
    """Write ``out`` (gzip TSV: chrom pos id ref alt gt) with every record the sample carries."""
    n = 0
    tmp = out.with_suffix(".tmp")
    with gzip.open(tmp, "wt") as sink:
        for contig in contigs:
            cache = cache_dir / f"backgrounds.{contig}.coding.vcf.gz"
            q = subprocess.run([bcftools, "query", "-s", sample_id, "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n",
                                str(cache)], capture_output=True, text=True, check=True).stdout
            for line in q.splitlines():
                c, p, i, r, a, gt = line.split("\t")
                if any(x not in {"0", ".", ""} for x in gt.replace("|", "/").split("/")):
                    sink.write(line + "\n")
                    n += 1
    tmp.rename(out)
    return n


def load_store(path: Path) -> list[tuple[str, int, str, str, str, str]]:
    rows = []
    with gzip.open(path, "rt") as h:
        for line in h:
            c, p, i, r, a, gt = line.rstrip("\n").split("\t")
            rows.append((c, int(p), i, r, a, gt))
    return rows


def write_run_vcf(store: list[tuple], keep: set[tuple[str, int, str, str]], sample_name: str, contigs: list[str],
                  out: Path, causal: tuple[str, int, str, str, str] | None = None) -> int:
    """VCF with the store records whose (chrom,pos,ref,alt) is in ``keep``, plus ``causal``
    = (chrom, pos, ref, alt, gt) when given. Records sorted by contig order then position."""
    order = {c: k for k, c in enumerate(contigs)}
    recs = [(c, p, i, r, a, gt) for c, p, i, r, a, gt in store if (c, p, r, a) in keep]
    if causal is not None:
        c, p, r, a, gt = causal
        recs.append((c, int(p), f"{c.removeprefix('chr')}:{p}:{r}:{a}", r, a, gt))
    recs.sort(key=lambda x: (order[x[0]], x[1], x[3], x[4]))
    lines = HEADER_FIXED + [f"##contig=<ID={c}>" for c in contigs]
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample_name]))
    lines += [f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\t.\tGT\t{gt}" for c, p, i, r, a, gt in recs]
    out.parent.mkdir(parents=True, exist_ok=True)
    with pysam.BGZFile(str(out), "wb") as h:      # BGZF, readable by htsjdk and Exomiser
        h.write(("\n".join(lines) + "\n").encode())
    return len(recs)
