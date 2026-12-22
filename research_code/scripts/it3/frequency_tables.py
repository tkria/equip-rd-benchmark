#!/usr/bin/env python3
"""Build per-background, threshold-agnostic frequency tables for one background cohort.

For every SNV a background carries (cache = one multi-sample VCF per contig), and for every rule
in configs/poc.yaml iteration3.frequency_rules, write the frozen status/action and the frequency
compared (``equip_rd.it3_filter``), as-is and — for cohorts flagged --lso — leave-self-out.
Panel lookup uses run_layer1.annotate_from_panel unchanged, so annotations are the frozen ones.

Output: <out>/<contig>.parquet with columns
  background_id, chrom, pos, ref, alt, alt_count, rule, lso, status, action, af
Candidate sets for any threshold come from ``it3_filter.is_candidate(action, af, t)``.

    uv run python scripts/it3/frequency_tables.py --cache-dir data/interim/it3/backgrounds_1kg120 \
        --manifest data/manifests/it3/backgrounds_it3_1kg.tsv --out data/interim/it3/freq/1kg120 --lso
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
os.environ.setdefault("PATH", "")
from equip_rd import frequency as fq  # noqa: E402
from equip_rd.config import bcftools, iteration3, load_poc_config  # noqa: E402
from equip_rd.it3_filter import decide, lso_annotation  # noqa: E402
from equip_rd.variants import is_snv, variant_key  # noqa: E402

spec = importlib.util.spec_from_file_location("run_layer1", ROOT / "scripts/run_layer1.py")
rl1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rl1)

PANEL = ROOT / "data/interim/gnomad/gnomad.exomes.v4.1.mane_v1_5_cds.af_panel.vcf.gz"


def alt_count(cell: str) -> int:
    return sum(1 for a in cell.replace("|", "/").split("/") if a not in {"0", ".", ""})


def fafmax_lookup(positions: list[tuple[str, int]], work: Path, bcftools: str) -> dict[str, float | None]:
    reg = work / "faf_positions.tsv"
    reg.write_text("".join(f"{c}\t{p}\n" for c, p in sorted(set(positions))))
    out = subprocess.run([bcftools, "query", "-R", str(reg), "-f", "%CHROM\t%POS\t%REF\t%ALT\t%fafmax_faf95_max\n",
                          str(PANEL)], capture_output=True, text=True, check=True).stdout
    res = {}
    for line in out.splitlines():
        c, p, r, a, f = line.split("\t")
        res[variant_key(c, int(p), r, a)] = None if f in (".", "") else float(f)
    return res


def one_contig(args: tuple) -> tuple[str, int, int]:
    contig, cache, out, background_of, group_of, lso, bcftools = args
    dst = out / f"{contig}.parquet"
    if dst.exists():
        return contig, -1, -1
    cfg_all, cfg = load_poc_config(ROOT), iteration3()
    rules = cfg["frequency_rules"]
    gpol = fq.GroupMaxPolicy.from_config(cfg_all)
    pol = fq.MissingnessPolicy.all_from_config(cfg_all)[0]          # primary policy
    faf_groups = tuple(cfg["faf"]["groups"])
    ci = float(cfg["faf"]["confidence"])
    samples = subprocess.run([bcftools, "query", "-l", str(cache)], capture_output=True, text=True,
                             check=True).stdout.split()
    q = subprocess.run([bcftools, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(cache)],
                       capture_output=True, text=True, check=True).stdout
    sites = []
    for line in q.splitlines():
        c, p, r, a, *gts = line.split("\t")
        if len(gts) != len(samples) or not is_snv(r, a):
            continue
        carriers = [(samples[i], alt_count(g)) for i, g in enumerate(gts) if alt_count(g) >= 1]
        carriers = [(s, n) for s, n in carriers if s in background_of]
        if carriers:
            sites.append((c, int(p), r, a, carriers))
    work = out / f"_work_{contig}"
    work.mkdir(parents=True, exist_ok=True)
    ann = rl1.annotate_from_panel(PANEL, [(c, p) for c, p, *_ in sites], cfg_all, work)
    faf = fafmax_lookup([(c, p) for c, p, *_ in sites], work, bcftools)
    rows = []
    for c, p, r, a, carriers in sites:
        key = variant_key(c, p, r, a)
        an = ann.get(key, fq.FrequencyAnnotation.absent())
        base = {rule: decide(an, rule, gpol, pol, fafmax=faf.get(key)) for rule in rules}
        cache_lso: dict[tuple[str, int], dict] = {}
        for sample, n in carriers:
            bg = background_of[sample]
            for rule in rules:
                d = base[rule]
                rows.append((bg, c, p, r, a, n, rule, False, d.status, d.action, d.af))
            if lso:
                g = group_of[sample]
                if (g, n) not in cache_lso:
                    la = lso_annotation(an, n, g)
                    cache_lso[(g, n)] = {rule: decide(la, rule, gpol, pol, faf_groups=faf_groups, faf_ci=ci,
                                                      recompute_faf=(rule == "faf95")) for rule in rules}
                for rule in rules:
                    d = cache_lso[(g, n)][rule]
                    rows.append((bg, c, p, r, a, n, rule, True, d.status, d.action, d.af))
    df = pd.DataFrame(rows, columns=["background_id", "chrom", "pos", "ref", "alt", "alt_count", "rule", "lso",
                                     "status", "action", "af"])
    for col in ("background_id", "chrom", "ref", "alt", "rule", "status", "action"):
        df[col] = df[col].astype("category")
    df.to_parquet(dst.with_suffix(".tmp"), index=False, compression="zstd")
    dst.with_suffix(".tmp").rename(dst)
    for f in work.iterdir():
        f.unlink()
    work.rmdir()
    return contig, len(sites), len(df)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache-dir", required=True)
    ap.add_argument("--manifest", required=True, help="background manifest (background_id, sample_id, population)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--lso", action="store_true", help="also write leave-self-out decisions (1KG cohorts)")
    ap.add_argument("--contigs", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--bcftools", default=bcftools())
    args = ap.parse_args()
    os.environ["PATH"] = str(Path(args.bcftools).parent) + os.pathsep + os.environ["PATH"]
    cfg = iteration3()
    rows = list(csv.DictReader(open(args.manifest), delimiter="\t"))
    background_of = {r["sample_id"]: r["background_id"] for r in rows}
    comp = cfg["exemplar_component"]
    group_of = {r["sample_id"]: comp.get(r["population"], "") for r in rows}
    if args.lso and any(not g for g in group_of.values()):
        raise SystemExit("--lso needs every background's population in iteration3.exemplar_component")
    contigs = args.contigs or list(load_poc_config(ROOT)["genome"]["analysis_contigs"])
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = []
    for c in contigs:
        cache = Path(args.cache_dir) / f"backgrounds.{c}.coding.vcf.gz"
        if not cache.exists():
            raise SystemExit(f"missing cache {cache}")
        jobs.append((c, cache, out, background_of, group_of, args.lso, args.bcftools))
    with ProcessPoolExecutor(args.workers) as ex:
        for contig, n_sites, n_rows in ex.map(one_contig, jobs):
            print(f"{contig}: {'done before' if n_sites < 0 else f'{n_sites} carried SNV sites, {n_rows} rows'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
