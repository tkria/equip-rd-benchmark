#!/usr/bin/env python3
"""KING kinship among the HGDP genomes used in iteration 4 (configs/poc.yaml iteration4.rescue.relatedness).

1. bcftools: the 140 iteration-3 HGDP backgrounds plus the six genomes of an additional HGDP group (not in this release) from the HGDP statphase autosomes;
   biallelic SNVs with MAF >= 0.05 among these samples; LD-pruned at r^2 > 0.1 in 1 Mb windows. One
   bcftools pipeline per autosome, run in parallel; the pruned BCFs are kept (small).
2. Hail `hl.king` (KING-robust) on the pruned sites, all pairs.
3. Unrelated panels: within each group, relatives (kinship > 0.0884) of a target are never in its panel, and
   each group is pruned to a maximal unrelated set (greedy: drop the sample with the most relatives first,
   ties by sample ID). Backgrounds are never removed.

Writes data/interim/it4/relatedness/{kinship_pairs.tsv, unrelated_sets.tsv} and the pruned BCFs.

    uv run python scripts/it4/relatedness_king.py --workers 4
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.config import iteration4  # noqa: E402

SRC = ROOT / "data/interim/oceanian_out_of_reference_v1/statphase_probe/hgdp_wgs.20190516.statphase.autosomes.vcf.gz"
SNAPSHOT = ROOT / "data/manifests/oceanian_v1/hgdp_wgs.20190516.metadata.snapshot.txt"
MAN = ROOT / "data/manifests/it3/backgrounds_it3_hgdp.tsv"
OUT = ROOT / "data/interim/it4/relatedness"
HAIL_PY = Path.home() / "miniforge3/envs/equip-rd-hail/bin/python"

HAIL_SCRIPT = r"""
import sys, hail as hl
src, out, tmp = sys.argv[1], sys.argv[2], sys.argv[3]
hl.init(tmp_dir=tmp, local_tmpdir=tmp, quiet=True, default_reference="GRCh38")
mt = hl.import_vcf(src, reference_genome="GRCh38", force_bgz=True)
kin = hl.king(mt.GT)
pairs = kin.entries()
pairs = pairs.filter(pairs.s_1 < pairs.s)
pairs.select(phi=pairs.phi).export(out)
"""


def prune_contig(args: tuple) -> Path:
    contig, samples_file, bcftools, min_maf, r2 = args
    dst = OUT / f"pruned.{contig}.bcf"
    if dst.exists():
        return dst
    cmd = (f"{bcftools} view -r {contig} -S {samples_file} --force-samples -m2 -M2 -v snps -Ou {SRC} | "
           f"{bcftools} +fill-tags -Ou -- -t MAF | "
           f"{bcftools} view -i 'MAF>={min_maf}' -Ou | "
           f"{bcftools} +prune -m r2={r2} -w 1000kb -Ob -o {dst}.tmp")
    subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
    Path(f"{dst}.tmp").rename(dst)
    return dst


def unrelated(members: list[str], related: set[frozenset]) -> list[str]:
    keep = sorted(members)
    while True:
        deg = {s: sum(1 for t in keep if t != s and frozenset((s, t)) in related) for s in keep}
        worst = max(deg.values(), default=0)
        if worst == 0:
            return keep
        drop = sorted(s for s, v in deg.items() if v == worst)[0]
        keep.remove(drop)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--bcftools", default=str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))
    ap.add_argument("--tmp", required=True, help="scratch directory for Hail (removed afterwards by the caller)")
    a = ap.parse_args()
    cfg4 = iteration4()
    rel = cfg4["rescue"]["relatedness"]
    cutoff = float(rel["exclude_kinship_above"])
    OUT.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(MAN, sep="\t", dtype=str)[["sample_id", "population"]]
    snap = pd.read_csv(SNAPSHOT, sep="\t", dtype=str)
    added = []
    for code, spec in cfg4["out_of_reference_groups_added"].items():
        ids = sorted(snap[snap.population.isin(spec["hgdp_populations"])]["sample"].unique())
        added += [dict(sample_id=s, population=code) for s in ids]
    groups = pd.concat([man, pd.DataFrame(added)], ignore_index=True).drop_duplicates("sample_id")
    samples_file = OUT / "samples.txt"
    samples_file.write_text("\n".join(groups.sample_id) + "\n")
    contigs = [f"chr{i}" for i in range(1, 23)]
    jobs = [(c, samples_file, a.bcftools, rel["snv_filter"]["min_maf"], rel["snv_filter"]["ld_prune_r2"]) for c in contigs]
    with ProcessPoolExecutor(a.workers) as ex:
        parts = list(ex.map(prune_contig, jobs))
    merged = OUT / "pruned.autosomes.vcf.bgz"
    if not merged.exists():
        subprocess.run([a.bcftools, "concat", "-Oz", "-o", str(merged), *map(str, parts)], check=True)
    n_sites = int(subprocess.run(["bash", "-c", f"{a.bcftools} view -H {merged} | wc -l"], capture_output=True,
                                 text=True, check=True).stdout)
    print(f"pruned sites: {n_sites:,}", flush=True)
    raw = OUT / "king_raw.tsv"
    script = OUT / "_king.py"
    script.write_text(HAIL_SCRIPT)
    jvm = HAIL_PY.parent.parent / "lib/jvm"                   # the Hail environment's own JDK (17)
    env = {**os.environ, "JAVA_HOME": str(jvm), "PATH": f"{jvm / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}"}
    subprocess.run([str(HAIL_PY), str(script), str(merged), str(raw), a.tmp], check=True, env=env)
    script.unlink()
    k = pd.read_csv(raw, sep="\t").rename(columns={"s_1": "sample_1", "s": "sample_2"})
    gmap = dict(zip(groups.sample_id, groups.population))
    k["group_1"], k["group_2"] = k.sample_1.map(gmap), k.sample_2.map(gmap)
    k["related"] = k.phi > cutoff
    k.to_csv(OUT / "kinship_pairs.tsv", sep="\t", index=False)
    raw.unlink()
    related = {frozenset((r.sample_1, r.sample_2)) for r in k[k.related].itertuples()}
    rows = []
    for g, sub in groups.groupby("population"):
        keep = set(unrelated(list(sub.sample_id), related))
        for s in sub.sample_id:
            n_rel = sum(1 for t in sub.sample_id if t != s and frozenset((s, t)) in related)
            rows.append(dict(sample_id=s, group=g, in_unrelated_set=s in keep, n_relatives_in_group=n_rel))
    u = pd.DataFrame(rows)
    u.to_csv(OUT / "unrelated_sets.tsv", sep="\t", index=False)
    print(u.groupby("group").agg(n=("sample_id", "size"), unrelated=("in_unrelated_set", "sum"),
                                 with_relatives=("n_relatives_in_group", lambda v: int((v > 0).sum()))).to_string())
    print(f"pairs above {cutoff}: {int(k.related.sum())} (within group: {int((k.related & (k.group_1 == k.group_2)).sum())})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
