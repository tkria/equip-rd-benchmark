#!/usr/bin/env python3
"""Iteration-4 rescue: local panels that are relatedness-pruned, faf95 local rule, controls, matched N,
cross-callset calibration and harm (configs/poc.yaml iteration4.rescue; docs/iteration4/design.md).

Combination with gnomAD is that of iteration 3 (scripts/it3/fig4_rescue_tables.py): for a background b and
a site b carries, eff = gnomAD group-max AF if the decision is `evaluate`, else 0; with local AC/AN from b's
panel (b excluded), the site is evaluated at max(eff, local) where local is AC/AN (point AF) or faf95(AC, AN);
AN = 0 keeps gnomAD's decision. Only the panel and the local statistic change.

Panels of b (group G; U_G = the group's maximal unrelated set; R(b) = b's relatives, kinship > 0.0884):
  unpruned      every other member of G (iteration 3; regression check)
  pruned        (U_G - {b}) - R(b)
  matched       N drawn from the pruned panel, N = the smallest pruned panel over the primary groups, 20 draws
  cross_callset controls only: N drawn from the 20 1000 Genomes backgrounds of the matched population, 20 draws

Outputs (data/interim/it4/rescue/):
  rescue_pruned.parquet  frequency-table rows (make_runs format) for rules rescue_point_af_pruned and
                         rescue_faf95_pruned, every background (ranking input)
  rescue_counts.tsv      per background, panel, local rule and draw: panel size, intrinsic candidates and
                         candidates surviving at the primary threshold
  harm_clinvar.tsv       per background: ClinVar 20260728 P/LP SNVs carried, candidates under gnomAD
                         group-max, and those each rescue rule removes

    uv run python scripts/it4/rescue_tables.py
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd import frequency as fq  # noqa: E402
from equip_rd.config import iteration3, iteration4, load_config  # noqa: E402
from equip_rd.faf import faf  # noqa: E402
from equip_rd.it3_filter import is_candidate  # noqa: E402

CACHE = ROOT / "data/interim/it4/backgrounds_hgdp146"
CACHE_1KG = ROOT / "data/interim/it3/backgrounds_1kg120"
MAN = ROOT / "data/manifests/it4/backgrounds_it4_hgdp146.tsv"
MAN_1KG = ROOT / "data/manifests/it3/backgrounds_it3_1kg.tsv"
FREQ = [ROOT / "data/interim/it3/freq/hgdp140"]
REL = ROOT / "data/interim/it4/relatedness"
CLINVAR = ROOT / "data/raw/clinvar/clinvar_20260728.vcf.gz"
OUT = ROOT / "data/interim/it4/rescue"
PRIMARY_GROUPS = ("OCE", "BIA", "MBU", "AMZ", "HYRI", "HAN", "FRA")


def genotypes(cache: Path, bcftools: str) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    """(samples, keys, alt counts, called alleles) of a multi-sample cache; missing alleles are not called."""
    samples = subprocess.run([bcftools, "query", "-l", str(cache)], capture_output=True, text=True, check=True).stdout.split()
    q = subprocess.run([bcftools, "query", "-f", "%CHROM:%POS:%REF:%ALT[\t%GT]\n", str(cache)],
                       capture_output=True, text=True, check=True).stdout.splitlines()
    keys, alt, called = [], np.zeros((len(q), len(samples)), np.int8), np.zeros((len(q), len(samples)), np.int8)
    for i, line in enumerate(q):
        k, *gts = line.split("\t")
        keys.append(k)
        for j, g in enumerate(gts):
            al = g.replace("|", "/").split("/")
            c = [x for x in al if x not in (".", "")]
            called[i, j] = len(c)
            alt[i, j] = sum(1 for x in c if x != "0")
    return samples, keys, alt, called


def plp_keys(review_ok: set[str]) -> set[str]:
    out = set()
    with gzip.open(CLINVAR, "rt") as h:
        for line in h:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if len(f[3]) != 1 or len(f[4]) != 1:
                continue
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            sig = info.get("CLNSIG", "")
            if sig in ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic") and info.get("CLNREVSTAT", "") in review_ok:
                out.add(f"chr{f[0]}:{f[1]}:{f[3]}:{f[4]}")
    return out


def decide_local(action: np.ndarray, af: np.ndarray, ac: np.ndarray, an: np.ndarray, rule: str, th: float):
    """Candidate flags and the (action, af) actually compared, for one background's sites."""
    eff = np.where((action == fq.ACTION_EVALUATE) & ~np.isnan(af), af, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        local = faf(ac, an) if rule == "faf95" else np.where(an > 0, ac / np.maximum(an, 1), 0.0)
    has = an > 0
    act = np.where(has, fq.ACTION_EVALUATE, action)
    val = np.where(has, np.maximum(eff, local), af)
    return is_candidate(act, val, th), act, val


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bcftools", default=str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))
    a = ap.parse_args()
    cfg3, cfg4, cfg_all = iteration3(), iteration4(), load_config()
    r4 = cfg4["rescue"]
    th, draws, seed = float(cfg3["primary_threshold"]), int(r4["matched_panel_draws"]), int(cfg4["bootstrap"]["seed"])
    review_ok = set(cfg_all["layers"]["layer2_causal_spikein"]["selection"]["review_status"])
    OUT.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv(MAN, sep="\t", dtype=str)
    group_of, bg_of = dict(zip(man.sample_id, man.population)), dict(zip(man.sample_id, man.background_id))
    unrel = pd.read_csv(REL / "unrelated_sets.tsv", sep="\t", dtype={"sample_id": str})
    kin = pd.read_csv(REL / "kinship_pairs.tsv", sep="\t", dtype={"sample_1": str, "sample_2": str})
    relatives = {s: set() for s in man.sample_id}
    for r in kin[kin.related].itertuples():
        relatives.setdefault(r.sample_1, set()).add(r.sample_2)
        relatives.setdefault(r.sample_2, set()).add(r.sample_1)
    U = {g: set(sub[sub.in_unrelated_set].sample_id) for g, sub in unrel.groupby("group")}
    members = {g: sorted(sub.sample_id) for g, sub in man.groupby("population")}
    eligible = {s: sorted((U[group_of[s]] - {s}) - relatives.get(s, set())) for s in man.sample_id}
    unpruned = {s: [t for t in members[group_of[s]] if t != s] for s in man.sample_id}
    matched_n = min(len(eligible[s]) for s in man.sample_id if group_of[s] in PRIMARY_GROUPS)
    print(f"matched panel N = {matched_n}", flush=True)
    rng = np.random.default_rng(seed)
    draws_of = {s: [sorted(rng.choice(eligible[s], size=min(matched_n, len(eligible[s])), replace=False)) for _ in range(draws)]
                for s in man.sample_id}
    m1 = pd.read_csv(MAN_1KG, sep="\t", dtype=str)
    calib = r4["cross_callset_calibration"]
    kg_members = {g: sorted(m1[m1.population == p].sample_id) for g, p in calib.items()}
    kg_draws = {s: [sorted(rng.choice(kg_members[group_of[s]], size=matched_n, replace=False)) for _ in range(draws)]
                for s in man.sample_id if group_of[s] in calib}

    dec = pd.concat([pd.read_parquet(p) for d in FREQ for p in sorted(d.glob("chr*.parquet"))], ignore_index=True)
    dec = dec[(dec.rule.astype(str) == "grpmax") & (~dec.lso)]
    for c in ("background_id", "chrom", "ref", "alt", "status", "action"):
        dec[c] = dec[c].astype(str)
    dec["key"] = dec.chrom + ":" + dec.pos.astype(str) + ":" + dec.ref + ":" + dec.alt
    plp = plp_keys(review_ok)
    print(f"ClinVar P/LP SNVs: {len(plp):,}", flush=True)

    rows_out, counts, harm = [], [], []
    for contig in [f"chr{i}" for i in range(1, 23)]:
        samples, keys, alt, called = genotypes(CACHE / f"backgrounds.{contig}.coding.vcf.gz", a.bcftools)
        sidx, kidx = {s: i for i, s in enumerate(samples)}, {k: i for i, k in enumerate(keys)}
        ks, kkeys, kalt, _ = genotypes(CACHE_1KG / f"backgrounds.{contig}.coding.vcf.gz", a.bcftools)
        kgi, kgk = {s: i for i, s in enumerate(ks)}, {k: i for i, k in enumerate(kkeys)}
        sub = dec[dec.chrom == contig]
        for bid, d in sub.groupby("background_id"):
            s = man.loc[man.background_id == bid, "sample_id"].iloc[0]
            g = group_of[s]
            ix = np.array([kidx[k] for k in d.key])
            action, af = d.action.to_numpy(), d.af.to_numpy(float)
            base = is_candidate(action, af, th)

            def panel_counts(panel):
                cols = [sidx[t] for t in panel]
                return alt[np.ix_(ix, cols)].sum(1).astype(float), called[np.ix_(ix, cols)].sum(1).astype(float)

            def record(kind, rule, draw, n, ac, an):
                cand, act, val = decide_local(action, af, ac, an, rule, th)
                counts.append((bid, g, contig, kind, rule, draw, n, len(d), int(base.sum()), int(cand.sum())))
                return cand, act, val

            for kind, panel in (("unpruned", unpruned[s]), ("pruned", eligible[s])):
                ac, an = panel_counts(panel)
                for rule in ("point_af", "faf95"):
                    cand, act, val = record(kind, rule, 0, len(panel), ac, an)
                    if kind == "pruned":
                        rname = f"rescue_{rule}_pruned"
                        st = np.where(an > 0, fq.STATUS_PRESENT, d.status.to_numpy())
                        rows_out.append(pd.DataFrame(dict(background_id=bid, chrom=d.chrom.to_numpy(), pos=d.pos.to_numpy(),
                                                          ref=d.ref.to_numpy(), alt=d.alt.to_numpy(),
                                                          alt_count=d.alt_count.to_numpy(), rule=rname, lso=False,
                                                          status=st, action=act, af=val)))
                        isplp = d.key.isin(plp).to_numpy()
                        harm.append((bid, g, contig, rule, int(isplp.sum()), int((isplp & base).sum()),
                                     int((isplp & base & ~cand).sum())))
            for j, panel in enumerate(draws_of[s]):
                ac, an = panel_counts(panel)
                for rule in ("point_af", "faf95"):
                    record("matched", rule, j, len(panel), ac, an)
            if s in kg_draws:
                kix = np.array([kgk.get(k, -1) for k in d.key])
                for j, panel in enumerate(kg_draws[s]):
                    cols = [kgi[t] for t in panel]
                    ac = np.where(kix >= 0, kalt[np.ix_(np.maximum(kix, 0), cols)].sum(1), 0).astype(float)
                    an = np.full(len(d), 2.0 * len(panel))          # the 1000 Genomes phased panel has no no-calls
                    for rule in ("point_af", "faf95"):
                        record("cross_callset", rule, j, len(panel), ac, an)
        print(contig, len(sub), flush=True)

    pd.concat(rows_out, ignore_index=True).to_parquet(OUT / "rescue_pruned.parquet", index=False, compression="zstd")
    c = pd.DataFrame(counts, columns=["background_id", "group", "chrom", "panel", "local_rule", "draw", "panel_n",
                                      "n_intrinsic", "n_gnomad_only", "n_surviving"])
    c = c.groupby(["background_id", "group", "panel", "local_rule", "draw", "panel_n"], as_index=False)[
        ["n_intrinsic", "n_gnomad_only", "n_surviving"]].sum()
    c.to_csv(OUT / "rescue_counts.tsv", sep="\t", index=False)
    h = pd.DataFrame(harm, columns=["background_id", "group", "chrom", "local_rule", "n_plp_carried",
                                    "n_plp_candidate_gnomad", "n_plp_removed"])
    h.groupby(["background_id", "group", "local_rule"], as_index=False)[
        ["n_plp_carried", "n_plp_candidate_gnomad", "n_plp_removed"]].sum().to_csv(OUT / "harm_clinvar.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sample_id=s, background_id=bg_of[s], group=group_of[s], n_unpruned=len(unpruned[s]),
                       n_eligible=len(eligible[s]), matched_n=matched_n) for s in man.sample_id]
                 ).to_csv(OUT / "panels.tsv", sep="\t", index=False)
    print("done", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
