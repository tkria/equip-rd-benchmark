#!/usr/bin/env python3
"""Fig 3: per-variant decisions when the reference is only the exemplar's own gnomAD component at
size N (standalone) or when that component is set to N inside the group-max rule (augmenting).

Decisions depend only on (variant, N), never on the background, so they are computed once per
variant and expanded to the population's backgrounds. Output is long format identical to
``frequency_tables.py`` so ``make_runs.py`` consumes it unchanged:
  <out>/<POP>.parquet  columns background_id, chrom, pos, ref, alt, alt_count, rule, lso, status, action, af
  pseudo background ``CAUSAL__<gene>`` rows carry the causal allele's decision under the same rules.
Rules (N from iteration3.reference_size_grid plus the component's full size; N=0 = no reference):
  ownAF_N<N>   own component AF_N < t   (frozen global_af ladder: absent/missing evidence retained)
  ownFaf_N<N>  own component faf95 from AC_N/AN_N, exact (G2 decision for perturbed references)
  aug_N<N>     group-max over all six broad groups with the component replaced by its N-subset
               (FIN, excluded from the frozen group-max, is added: the augmenting design)
Iteration 5: --catalogue chooses the causal alleles (default catalogue v2, the iteration-3 behaviour), and --causal-panel adds the
official downsampling counts AT the causal loci (extracted separately; the background panels hold no causal locus, so without it a
causal allele is treated as absent from the size-N reference, as in iteration 3).
"""
from __future__ import annotations
import argparse, csv, importlib.util, json, os, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from equip_rd import frequency as fq  # noqa: E402
from equip_rd.config import iteration3, load_poc_config  # noqa: E402
from equip_rd.it3_filter import decide  # noqa: E402
spec = importlib.util.spec_from_file_location("run_layer1", ROOT / "scripts/run_layer1.py")
rl1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(rl1)

PANEL = ROOT / "data/interim/gnomad/gnomad.exomes.v4.1.mane_v1_5_cds.af_panel.vcf.gz"
PANEL_DIRS = [ROOT / "data/interim/iteration2_scaleup/matched_n_5pop/panels", ROOT / "data/interim/it3/panels"]
FULL_N = {"afr": 16740, "eas": 19850, "fin": 26710, "sas": 43129, "amr": 22362, "nfe": 556006}


def load_component_panel(comp: str, levels: list[int]) -> dict[str, tuple]:
    """variant_key -> {N: (AC, AN)} from the per-contig downsampling panels."""
    out = {}
    for root in PANEL_DIRS:
        d = root / comp
        files = sorted(d.glob(f"{comp}_downsampling.chr*.tsv.gz")) if d.exists() else []
        if not files:
            continue
        for f in files:
            df = pd.read_csv(f, sep="\t", dtype=str, na_values=["NA"], keep_default_na=False)
            for L in levels:
                if f"n{L}_AC" not in df.columns:
                    raise SystemExit(f"{f.name} lacks level {L}")
            vk = df["variant_key"].to_numpy()
            cols = {L: (pd.to_numeric(df[f"n{L}_AC"], errors="coerce").to_numpy(), pd.to_numeric(df[f"n{L}_AN"], errors="coerce").to_numpy()) for L in levels}
            for i, k in enumerate(vk):
                out[k] = {L: (cols[L][0][i], cols[L][1][i]) for L in levels}
        return out
    raise SystemExit(f"no downsampling panel for {comp}")


def load_causal_panel(root: Path, comp: str, levels: list[int]) -> dict[str, dict]:
    """variant_key -> {N: (AC, AN)} from the causal-locus extraction (one directory per group, named <comp> + optional label)."""
    dirs = sorted(d for d in root.iterdir() if d.is_dir() and (d.name == comp or d.name.startswith(comp + "_")))
    if len(dirs) != 1:
        raise SystemExit(f"expected one causal-panel directory for {comp} under {root}, found {[d.name for d in dirs]}")
    out = {}
    for f in sorted(dirs[0].glob(f"{comp}_downsampling.chr*.tsv.gz")):
        df = pd.read_csv(f, sep="\t", dtype=str, na_values=["NA"], keep_default_na=False)
        for L in levels:
            if f"n{L}_AC" not in df.columns:
                raise SystemExit(f"{f.name} lacks level {L}")
        cols = {L: (pd.to_numeric(df[f"n{L}_AC"], errors="coerce").to_numpy(), pd.to_numeric(df[f"n{L}_AN"], errors="coerce").to_numpy()) for L in levels}
        for i, k in enumerate(df["variant_key"].to_numpy()):
            out[k] = {L: (cols[L][0][i], cols[L][1][i]) for L in levels}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--population", required=True); ap.add_argument("--out", default=str(ROOT / "data/interim/it3/fig3"))
    ap.add_argument("--bcftools", default=str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))
    ap.add_argument("--catalogue", default=str(ROOT / "data/manifests/it3/catalogue_v2/causal_variants_it3_catalogue_v2.tsv"))
    ap.add_argument("--causal-panel", default=None,
                    help="directory with <comp>*/<comp>_downsampling.chr*.tsv.gz extracted at the causal loci (iteration5.causal_downsampling)")
    a = ap.parse_args()
    os.environ["PATH"] = str(Path(a.bcftools).parent) + os.pathsep + os.environ["PATH"]
    cfg, cfg_all = iteration3(), load_poc_config(ROOT)
    pop = a.population; comp = cfg["exemplar_component"][pop]
    grid = list(cfg["reference_size_grid"]); full = FULL_N[comp]
    levels = grid + [full]
    print(f"{pop} <-> {comp}: levels {levels}", flush=True)
    gpol_base = fq.GroupMaxPolicy.from_config(cfg_all)
    gpol = gpol_base if comp in gpol_base.included_groups else fq.augmented_group_max_policy(gpol_base, comp)
    miss = fq.MissingnessPolicy.all_from_config(cfg_all)[0]
    # carried variants per background
    man = pd.read_csv(ROOT / "data/manifests/it3/backgrounds_it3_1kg.tsv", sep="\t", dtype=str)
    bgs = set(man[man.population == pop].background_id)
    parts = []
    for p in sorted((ROOT / "data/interim/it3/freq/1kg120").glob("chr*.parquet")):
        t = pd.read_parquet(p, columns=["background_id", "chrom", "pos", "ref", "alt", "alt_count", "rule", "lso"])
        t = t[(t.background_id.astype(str).isin(bgs)) & (t.rule.astype(str) == "grpmax") & (~t.lso)]
        parts.append(t)
    car = pd.concat(parts, ignore_index=True)
    for c in ("background_id", "chrom", "ref", "alt"):
        car[c] = car[c].astype(str)
    car["key"] = car.chrom + ":" + car.pos.astype(str) + ":" + car.ref + ":" + car.alt
    cat = [r for r in csv.DictReader(open(a.catalogue), delimiter="\t")]
    causal_keys = {r["gene"]: r["variant_key"] for r in cat}
    all_keys = sorted(set(car.key) | set(causal_keys.values()))
    pos = sorted({(k.split(":")[0], int(k.split(":")[1])) for k in all_keys})
    work = Path(a.out) / f"_work_{pop}"; work.mkdir(parents=True, exist_ok=True)
    ann = rl1.annotate_from_panel(PANEL, pos, cfg_all, work)
    comp_panel = load_component_panel(comp, levels)
    if a.causal_panel:
        cp = load_causal_panel(Path(a.causal_panel), comp, levels)
        added = {k: v for k, v in cp.items() if k in set(causal_keys.values())}
        clash = [k for k in added if k in comp_panel
                 and not all(np.array_equal(np.array(comp_panel[k][L], float), np.array(added[k][L], float), equal_nan=True) for L in levels)]
        if clash:
            raise SystemExit(f"causal panel disagrees with the background panel at {clash[:5]}")
        comp_panel.update(added)
        print(f"causal panel: {len(added)} causal alleles with downsampling rows (of {len(causal_keys)})", flush=True)
    print(f"variants {len(all_keys):,}; component rows {len(comp_panel):,}", flush=True)

    def n_ann(a0: fq.FrequencyAnnotation, N: int, key: str):
        """annotation of the standalone own-component reference at size N; None when no row."""
        if not a0.matched:
            return a0
        row = comp_panel.get(key)
        if row is None:
            return fq.FrequencyAnnotation.absent()           # genuinely absent from the exome reference
        ac, an = row[N]
        ac = None if np.isnan(ac) else int(ac); an = None if np.isnan(an) else int(an)
        af = (ac / an) if (ac is not None and an) else None
        return replace(a0, global_ac=ac, global_an=an, global_af=af, group_af={"own": af}, group_an={"own": an}, group_ac={"own": ac})

    def aug_ann(a0: fq.FrequencyAnnotation, N: int, key: str):
        if not a0.matched:
            return a0
        row = comp_panel.get(key)
        if row is None:
            ac = an = af = None
        else:
            ac, an = row[N]
            ac = None if np.isnan(ac) else int(ac); an = None if np.isnan(an) else int(an)
            af = (ac / an) if (ac is not None and an) else None
        ga, gn, gc = dict(a0.group_af), dict(a0.group_an), dict(a0.group_ac)
        ga[comp], gn[comp], gc[comp] = af, an, ac
        return replace(a0, group_af=ga, group_an=gn, group_ac=gc)

    rows = []
    for k in all_keys:
        a0 = ann.get(k, fq.FrequencyAnnotation.absent())
        # N = 0: no reference at all -> every variant is a candidate
        rows.append((k, "ownAF_N0", "none", fq.ACTION_RETAIN, np.nan))
        for N in levels:
            d = decide(n_ann(a0, N, k), "global", gpol, miss)
            rows.append((k, f"ownAF_N{N}", d.status, d.action, np.nan if d.af is None else d.af))
            if d.status == fq.STATUS_PRESENT:
                dd = decide(n_ann(a0, N, k), "faf95", gpol, miss, faf_groups=("own",), recompute_faf=True)
            else:
                dd = d
            rows.append((k, f"ownFaf_N{N}", dd.status, dd.action, np.nan if dd.af is None else dd.af))
            g = decide(aug_ann(a0, N, k), "grpmax", gpol, miss)
            rows.append((k, f"aug_N{N}", g.status, g.action, np.nan if g.af is None else g.af))
    dec = pd.DataFrame(rows, columns=["key", "rule", "status", "action", "af"])
    for c in ("rule", "status", "action"):
        dec[c] = dec[c].astype("category")
    # expand to backgrounds
    long = car[["background_id", "key", "chrom", "pos", "ref", "alt", "alt_count"]].merge(dec, on="key", how="left")
    long["lso"] = False
    # causal pseudo rows
    crow = []
    for gene, k in causal_keys.items():
        sub = dec[dec.key == k].copy()
        sub["background_id"] = f"CAUSAL__{gene}"
        c, p, r, al = k.split(":")
        sub["chrom"], sub["pos"], sub["ref"], sub["alt"], sub["alt_count"], sub["lso"] = c, int(p), r, al, 1, False
        crow.append(sub)
    long = pd.concat([long] + crow, ignore_index=True)
    long = long.drop(columns="key")
    for c in ("background_id", "chrom", "ref", "alt"):
        long[c] = long[c].astype("category")
    (Path(a.out) / pop).mkdir(parents=True, exist_ok=True)
    out = Path(a.out) / pop / f"{pop}.parquet"
    long.to_parquet(out, index=False, compression="zstd")
    for f in work.iterdir():
        f.unlink()
    work.rmdir()
    print(f"wrote {out} ({len(long):,} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
