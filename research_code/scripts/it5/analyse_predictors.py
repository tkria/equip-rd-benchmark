#!/usr/bin/env python3
"""Iteration 5 (A2-A6): predictor tables and reference-size recall on the 300-disease union (docs/iteration5/design.md).

  it5_stage_ratio       candidates per background after the frequency filter (group-max, primary threshold) and after each
                        predictor's cutoff; group median / reference median, and the change in log2 ratio across the cutoff
                        (within domain = primary; out-of-domain retained = whole-list bound). Conditions: gnomad (both cohorts),
                        rescue_faf95_pruned and rescue_point_af_pruned (HGDP, full pruned local panel).
  it5_predictor_recall  the causal variant ranked among a background's candidates by one predictor's score alone (conservative:
                        1 + candidates scoring >= the causal score; unscored candidates never count), recall at rank 1 and 5 per
                        group and the difference to the reference, paired over the diseases the predictor scores. Same conditions.
  it5_refsize_recall    recall against the size N of the own-population reference (standalone point AF, primary threshold), for
                        Exomiser (ranked runs; N = 0 from the no-filter arms) and for each predictor alone. A causal variant that
                        the size-N reference filters is a miss (official downsampling counts at the causal locus).
BayesDel_addAF on the 1000 Genomes backgrounds is also reported with each background's own alleles removed from its frequency
input (score = emulated_own_genome_removed): gate-G5b model, dbNSFP 1000 Genomes phase 3 global and superpopulation counts
corrected (AF x AN recovers the counts), ExAC unchanged.

    uv run python scripts/it5/analyse_predictors.py --out results/source_data [--skip-refsize]
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts/it3")); sys.path.insert(0, str(ROOT / "scripts/it4"))
from equip_rd import bootstrap as bs  # noqa: E402
from equip_rd.config import iteration3, iteration4, iteration5  # noqa: E402
from equip_rd.figures import contracts  # noqa: E402
from equip_rd.it3_filter import is_candidate  # noqa: E402
from analyse_fig5 import cutoffs  # noqa: E402
from analyse_predictors_af import bin_fit  # noqa: E402

IT3, IT4, IT5 = ROOT / "data/interim/it3", ROOT / "data/interim/it4", ROOT / "data/interim/it5"
PRED = IT5 / "predictors"
PREDICTORS = ["BayesDel_addAF", "BayesDel_noAF", "ClinPred", "REVEL", "AlphaMissense"]
MAN = {"1KG": ROOT / "data/manifests/it3/backgrounds_it3_1kg.tsv", "HGDP": ROOT / "data/manifests/it4/backgrounds_it4_hgdp146.tsv"}
FULL_N = {"YRI": 16740, "CHB": 19850, "MXL": 22362, "FIN": 26710, "PJL": 43129, "CEU": 556006}
SUPERPOP = {"YRI": "AFR", "CEU": "EUR", "FIN": "EUR", "CHB": "EAS", "PJL": "SAS", "MXL": "AMR"}
AN_1KGP3 = {"1000Gp3_AF": 5008, "1000Gp3_AFR_AF": 1322, "1000Gp3_EUR_AF": 1006, "1000Gp3_AMR_AF": 694,
            "1000Gp3_EAS_AF": 1008, "1000Gp3_SAS_AF": 978}
AF_EXAC = ["ExAC_AF", "ExAC_AFR_AF", "ExAC_AMR_AF", "ExAC_EAS_AF", "ExAC_FIN_AF", "ExAC_NFE_AF", "ExAC_SAS_AF"]
EMU = "BayesDel_addAF__emu"


# ----------------------------------------------------------------------------------------------- inputs
def load_scores() -> tuple[pd.DataFrame, pd.Index, pd.Index]:
    d = pd.read_csv(PRED / "scores/dbnsfp.tsv", sep="\t", usecols=["variant_key", "REVEL", "BayesDel_noAF", "BayesDel_addAF", "ClinPred"])
    a = pd.read_csv(PRED / "scores/alphamissense.tsv", sep="\t", usecols=["variant_key", "AlphaMissense"])
    d, a = d.drop_duplicates("variant_key").set_index("variant_key"), a.drop_duplicates("variant_key").set_index("variant_key")
    s = d.join(a, how="outer")
    return s, d.index, a.index


def candidate_rows(paths: list[Path], rule: str, lso: bool, th: float) -> pd.DataFrame:
    parts = []
    for p in paths:
        t = pd.read_parquet(p, columns=["background_id", "chrom", "pos", "ref", "alt", "alt_count", "rule", "lso", "action", "af"])
        t = t[(t.rule.astype(str) == rule) & (t.lso == lso)]
        t = t[~t.background_id.astype(str).str.startswith("CAUSAL__")]
        keep = is_candidate(t.action.astype(str).to_numpy(), t.af.to_numpy(float), th)
        t = t[keep]
        parts.append(pd.DataFrame({"background_id": t.background_id.astype(str).to_numpy(),
                                   "variant_key": (t.chrom.astype(str) + ":" + t.pos.astype(str) + ":" + t.ref.astype(str) + ":"
                                                   + t.alt.astype(str)).to_numpy(),
                                   "alt_count": t.alt_count.to_numpy()}))
    return pd.concat(parts, ignore_index=True)


def attach_scores(c: pd.DataFrame, s: pd.DataFrame, in_db: pd.Index, in_am: pd.Index, cut: dict) -> pd.DataFrame:
    sc = s.reindex(c.variant_key.to_numpy())
    for p in PREDICTORS:
        c[p] = sc[p].to_numpy(float)
    c["in_db"] = c.variant_key.isin(in_db).to_numpy()
    c["in_am"] = c.variant_key.isin(in_am).to_numpy()
    return c


def emulation_fit():
    """Gate-G5b fit exactly as scripts/it4/analyse_predictors_af.py (salted 20% held out)."""
    cfg4 = iteration4()
    tr = pd.read_csv(IT4 / "predictors/g5b_train.tsv", sep="\t", usecols=["variant_key", "BayesDel_addAF_score", "BayesDel_noAF_score",
                                                                        "maxaf_source"]).dropna(subset=["BayesDel_addAF_score", "BayesDel_noAF_score"])
    tr["lmaf"] = np.log10(tr.maxaf_source.fillna(0) + 1e-6)
    frac = float(cfg4["g5b_emulated_recompute"]["heldout_fraction"])
    held = tr.variant_key.map(lambda k: int(hashlib.sha256(f"g5b_heldout:{k}".encode()).hexdigest(), 16) % 100 < 100 * frac).astype(bool)
    return bin_fit(tr.BayesDel_noAF_score[~held].to_numpy(), tr.lmaf[~held].to_numpy(), tr.BayesDel_addAF_score[~held].to_numpy())


def add_lso_emulation(c: pd.DataFrame, pop_of: dict, fit) -> dict:
    """Column EMU: BayesDel_addAF with the background's own alleles removed from the 1000 Genomes phase 3 counts."""
    ctx = pd.read_csv(PRED / "context.tsv", sep="\t").drop_duplicates("variant_key").set_index("variant_key")
    x = ctx.reindex(c.variant_key.to_numpy())
    cols = list(AN_1KGP3) + AF_EXAC
    m_obs = x[cols].max(axis=1, skipna=True).to_numpy(float)
    ref = x.maxaf_source.to_numpy(float)
    agree = np.allclose(np.nan_to_num(m_obs, nan=-1), np.nan_to_num(ref, nan=-1), rtol=0, atol=1e-12)
    corr = x[cols].copy()
    own = c.alt_count.to_numpy(float)
    sp = np.array([SUPERPOP[pop_of[b]] for b in c.background_id])
    negative = 0
    for col, an in AN_1KGP3.items():
        if col == "1000Gp3_AF":
            mask = np.ones(len(c), bool)
        else:
            mask = sp == col.split("_")[1]
        af = corr[col].to_numpy(float)
        ac = np.rint(af * an)
        new = (ac - own) / (an - 2)
        negative += int(np.sum(mask & ~np.isnan(af) & (new < 0)))
        corr[col] = np.where(mask & ~np.isnan(af), np.clip(new, 0, None), af)
    m_lso = corr.max(axis=1, skipna=True).to_numpy(float)
    no, add = x.BayesDel_noAF_score.to_numpy(float), c.BayesDel_addAF.to_numpy(float)
    ok = ~np.isnan(no) & ~np.isnan(add)
    emu = np.full(len(c), np.nan)
    emu[ok] = add[ok] + fit(no[ok], np.log10(np.nan_to_num(m_lso[ok], nan=0) + 1e-6)) - fit(no[ok], np.log10(np.nan_to_num(m_obs[ok], nan=0) + 1e-6))
    c[EMU] = emu
    return {"maxaf_reproduced": bool(agree), "own_count_above_source_count": negative,
            "rows_changed_maxaf": int(np.sum(ok & (np.nan_to_num(m_lso, nan=0) != np.nan_to_num(m_obs, nan=0))))}


# ----------------------------------------------------------------------------------------------- measures
def passes(c: pd.DataFrame, p: str, cut: dict, col: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(in domain, in domain and (unscored or >= cutoff)) per candidate row (iteration-4 predictor_flags definition)."""
    dom = (c.in_am if p == "AlphaMissense" else c.in_db).to_numpy()
    v = c[col or p].to_numpy(float)
    return dom, dom & (np.isnan(v) | (v >= cut[p]))


def per_background_counts(c: pd.DataFrame, cut: dict, emu: bool) -> pd.DataFrame:
    out = pd.DataFrame({"background_id": c.background_id, "all": 1})
    for p, col in [(p, p) for p in PREDICTORS] + ([("BayesDel_addAF", EMU)] if emu else []):
        tag = col
        dom, ok = passes(c, p, cut, col)
        out[f"{tag}|dom"], out[f"{tag}|pass"] = dom, ok
        out[f"{tag}|retained"] = ~dom | ok
    return out.groupby("background_id").sum().astype(float)


def ratio_rows(cnt: pd.DataFrame, pop_of: dict, pairs: list, cohort: str, condition: str, emu: bool, reps: int, rng) -> list[dict]:
    rows = []
    def med(v, idx):
        return np.median(v[idx], axis=1)
    for g, ref in pairs:
        A = cnt.loc[[b for b in cnt.index if pop_of[b] == g]]
        B = cnt.loc[[b for b in cnt.index if pop_of[b] in ref]]
        if A.empty or B.empty:
            continue
        ia, ib = rng.integers(0, len(A), (reps, len(A))), rng.integers(0, len(B), (reps, len(B)))
        def r(col):
            a, b = A[col].to_numpy(), B[col].to_numpy()
            return float(np.median(a) / np.median(b)), med(a, ia) / med(b, ib), float(np.median(a)), float(np.median(b))
        base = dict(cohort=cohort, condition=condition, group=g, reference="+".join(ref), n_backgrounds=len(A))
        est, boots, ma, mb = r("all")
        rows.append(dict(base, predictor="none", score="observed", domain="all_candidates", median_group=ma, median_reference=mb,
                         ratio=est, ci_low=float(np.quantile(boots, .025)), ci_high=float(np.quantile(boots, .975)),
                         log2_change=np.nan, change_ci_low=np.nan, change_ci_high=np.nan))
        for p, col in [(p, p) for p in PREDICTORS] + ([("BayesDel_addAF", EMU)] if emu else []):
            score = "emulated_own_genome_removed" if col == EMU else "observed"
            for domain, after, before in (("within_domain", f"{col}|pass", f"{col}|dom"),
                                          ("out_of_domain_retained", f"{col}|retained", "all")):
                e1, b1, ma, mb = r(after)
                e0, b0, _, _ = r(before)
                ch = np.log2(b1) - np.log2(b0)
                rows.append(dict(base, predictor=p, score=score, domain=domain, median_group=ma, median_reference=mb, ratio=e1,
                                 ci_low=float(np.quantile(b1, .025)), ci_high=float(np.quantile(b1, .975)),
                                 log2_change=float(np.log2(e1) - np.log2(e0)),
                                 change_ci_low=float(np.nanquantile(ch, .025)), change_ci_high=float(np.nanquantile(ch, .975))))
    return rows


def rank_matrix(c: pd.DataFrame, col: str, causal: np.ndarray, bgs: list[str]) -> np.ndarray:
    """[background, disease] conservative rank of the causal variant by one score; NaN where the causal variant is unscored."""
    R = np.full((len(bgs), len(causal)), np.nan)
    ok = ~np.isnan(causal)
    idx = c.groupby("background_id").indices
    vals = c[col].to_numpy(float)
    for i, b in enumerate(bgs):
        v = vals[idx[b]] if b in idx else np.array([])
        v = np.sort(v[~np.isnan(v)])
        R[i, ok] = 1 + (len(v) - np.searchsorted(v, causal[ok], side="left"))
    return R


def recall_rows(c: pd.DataFrame, cat: pd.DataFrame, s: pd.DataFrame, pop_of: dict, pairs: list, cohort: str, condition: str,
                emu: bool, reps: int, rng, check: list | None = None) -> list[dict]:
    need = {g for g, _ in pairs} | {r for _, ref in pairs for r in ref}
    bgs = sorted(b for b in pop_of if pop_of[b] in need)
    v2 = (cat.case_set_id == "it3_catalogue_v2").to_numpy()
    rows = []
    for p, col in [(p, p) for p in PREDICTORS] + ([("BayesDel_addAF", EMU)] if emu else []):
        causal = s.reindex(cat.variant_key)[p].to_numpy(float)
        R = rank_matrix(c, col, causal, bgs)
        scored = ~np.isnan(causal)
        score = "emulated_own_genome_removed" if col == EMU else "observed"
        if check is not None and col != EMU:
            for g in sorted({pop_of[b] for b in bgs}):
                ii = [i for i, b in enumerate(bgs) if pop_of[b] == g]
                M = R[ii][:, scored & v2]
                check.append(dict(group=g, predictor=p, recall=float((M <= 1).mean())))
        for k in (1, 5):
            H = np.where(np.isnan(R), np.nan, (R <= k).astype(float))[:, scored]
            done = set()
            for g, ref in pairs:
                ig = [i for i, b in enumerate(bgs) if pop_of[b] == g]
                ir = [i for i, b in enumerate(bgs) if pop_of[b] in ref]
                if not ig or not ir:
                    continue
                m, lo, hi = bs.crossed_mean(H[ig], reps, rng)
                d, dlo, dhi = bs.crossed_diff(H[ig], H[ir], reps, rng)
                rows.append(dict(cohort=cohort, condition=condition, group=g, reference="+".join(ref), predictor=p, score=score, k=k,
                                 n_diseases=int(scored.sum()), n_backgrounds=len(ig), recall=m, ci_low=lo, ci_high=hi,
                                 difference=d, diff_ci_low=dlo, diff_ci_high=dhi))
                for rg in ref:
                    if rg in done or rg in [x for x, _ in pairs]:
                        continue
                    done.add(rg)
                    ii = [i for i, b in enumerate(bgs) if pop_of[b] == rg]
                    m, lo, hi = bs.crossed_mean(H[ii], reps, rng)
                    rows.append(dict(cohort=cohort, condition=condition, group=rg, reference=rg, predictor=p, score=score, k=k,
                                     n_diseases=int(scored.sum()), n_backgrounds=len(ii), recall=m, ci_low=lo, ci_high=hi,
                                     difference=np.nan, diff_ci_low=np.nan, diff_ci_high=np.nan))
    return rows


# ----------------------------------------------------------------------------------------------- reference size
def causal_decisions(pop: str, cat: pd.DataFrame, th: float) -> pd.DataFrame:
    """gene x N -> causal variant retained by the standalone size-N reference (official downsampling at the causal locus)."""
    t = pd.read_parquet(IT5 / f"fig3/{pop}/{pop}.parquet", columns=["background_id", "rule", "action", "af"])
    t = t[t.background_id.astype(str).str.startswith("CAUSAL__") & t.rule.astype(str).str.startswith("ownAF_N")]
    t = t.assign(gene=t.background_id.astype(str).str.replace("CAUSAL__", "", regex=False),
                 n=t.rule.astype(str).str.extract(r"_N(\d+)$")[0].astype(int))
    t["retained"] = is_candidate(t.action.astype(str).to_numpy(), t.af.to_numpy(float), th)
    d = t.pivot_table(index="gene", columns="n", values="retained", aggfunc="first")
    missing = sorted(set(cat.gene) - set(d.index))
    if missing:
        raise SystemExit(f"{pop}: no causal decision for {missing[:5]}")
    return d.reindex(cat.gene)


def exomiser_refsize(pop: str, cat: pd.DataFrame, dec: pd.DataFrame, ns: list[int], reps: int, rng) -> list[dict]:
    """Exomiser recall@1 on the union; None rows if the second catalogue is not ranked yet."""
    def load(wp: Path, rule_prefix: str | None):
        if not (wp / "runs.tsv").exists():
            return None
        r = pd.read_csv(wp / "runs.tsv", sep="\t", dtype={"run_hash": str})
        parts = sorted((wp / "results").glob("part-*.parquet"))
        if not parts:
            return None
        res = pd.concat([pd.read_parquet(p, columns=["run_hash", "gene_rank", "found"]) for p in parts]).drop_duplicates("run_hash")
        r = r.merge(res, on="run_hash", how="left")
        if rule_prefix:
            r = r[r.rule.str.startswith(rule_prefix)]
        return r
    own = [load(IT3 / f"wp_fig3_{pop}_own", "ownAF_N"), load(IT5 / f"wp_v3_refsize_{pop}", "ownAF_N")]
    nf = [load(IT3 / "wp_fig2_nofilter", None), load(IT5 / "wp_v3_nofilter", None)]
    if any(x is None for x in own + nf):
        print(f"[refsize Exomiser] {pop}: second catalogue not ranked yet, skipped", flush=True)
        return []
    o = pd.concat(own, ignore_index=True); o["n"] = o.rule.str.extract(r"_N(\d+)$")[0].astype(int)
    z = pd.concat(nf, ignore_index=True); z = z[z.population == pop].assign(n=0)
    rows = []
    for n in ns:
        d = z if n == 0 else o[o.n == n]
        retained = d.gene.map(dec[n]).astype(bool) if n else pd.Series(True, index=d.index)
        ranked = d[retained & (d.causal_retained == 1)]
        if ranked.found.isna().any():
            print(f"[refsize Exomiser] {pop} N={n}: {int(ranked.found.isna().sum())} runs not ranked, skipped", flush=True)
            return []
        hit = (retained & (d.gene_rank <= 1) & d.gene_rank.notna()).astype(float)
        piv = d.assign(hit=hit).pivot_table(index="background_id", columns="gene", values="hit", aggfunc="first").reindex(columns=cat.gene)
        if piv.isna().any().any():
            raise SystemExit(f"{pop} N={n}: incomplete background x disease matrix ({int(piv.isna().sum().sum())} cells)")
        m, lo, hi = bs.crossed_mean(piv.to_numpy(float), reps, rng)
        rows.append(dict(population=pop, n=n, is_full=n == FULL_N[pop], tool="Exomiser", k=1, n_diseases=piv.shape[1],
                         n_backgrounds=piv.shape[0], n_causal_filtered=int((~retained).sum()), recall=m, ci_low=lo, ci_high=hi))
    return rows


def predictor_refsize(pop: str, cat: pd.DataFrame, dec: pd.DataFrame, s: pd.DataFrame, ns: list[int], th: float, reps: int, rng) -> list[dict]:
    rows = []
    for n in ns:
        c = candidate_rows([IT5 / f"fig3/{pop}/{pop}.parquet"], f"ownAF_N{n}", False, th)
        c = attach_scores(c, s, pd.Index([]), pd.Index([]), {})
        bgs = sorted(c.background_id.unique())
        retained = dec[n].to_numpy(bool) if n else np.ones(len(cat), bool)
        for p in PREDICTORS:
            causal = s.reindex(cat.variant_key)[p].to_numpy(float)
            R = rank_matrix(c, p, causal, bgs)
            scored = ~np.isnan(causal)
            for k in (1, 5):
                H = np.where(np.isnan(R), np.nan, ((R <= k) & retained[None, :]).astype(float))[:, scored]
                m, lo, hi = bs.crossed_mean(H, reps, rng)
                rows.append(dict(population=pop, n=n, is_full=n == FULL_N[pop], tool=f"predictor:{p}", k=k, n_diseases=int(scored.sum()),
                                 n_backgrounds=len(bgs), n_causal_filtered=int((~retained[scored]).sum()) * len(bgs),
                                 recall=m, ci_low=lo, ci_high=hi))
    return rows


# ----------------------------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(ROOT / "results/source_data"))
    ap.add_argument("--skip-refsize", action="store_true")
    ap.add_argument("--skip-cohorts", action="store_true")
    a = ap.parse_args()
    cfg3, cfg4, cfg5 = iteration3(), iteration4(), iteration5()
    reps, seed = int(cfg5["bootstrap"]["replicates"]), int(cfg5["bootstrap"]["seed"])
    th = float(cfg3["primary_threshold"])
    oor, ctrl = list(cfg3["out_of_reference_groups"]), list(cfg3["same_callset_controls"])
    added = list(cfg4["out_of_reference_groups_added"])
    declared = {g: list(v) for g, v in cfg4["fig4_reference"].items()}
    ref1 = cfg3["ratio_reference_population"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    s, in_db, in_am = load_scores()
    cut = cutoffs(cfg3)
    cat = pd.read_csv(cfg5["disease_set"] if Path(cfg5["disease_set"]).is_absolute() else ROOT / cfg5["disease_set"], sep="\t", dtype=str)
    assert len(cat) == 300
    man = {k: pd.read_csv(v, sep="\t", dtype=str) for k, v in MAN.items()}
    pop_of = {k: dict(zip(m.background_id, m.population)) for k, m in man.items()}
    tables = {}

    if not a.skip_cohorts:
        rng_s, rng_r = bs.stream("it5_stage_ratio", seed), bs.stream("it5_predictor_recall", seed)
        stage, recall, check = [], [], []
        pairs = {"1KG": [(g, [ref1]) for g in cfg3["populations_1kg"] if g != ref1],
                 "HGDP": [(g, declared[g]) for g in oor + added]}
        inputs = [("1KG", "gnomad", sorted((IT3 / "freq/1kg120").glob("chr*.parquet")), "grpmax", True),
                  ("HGDP", "gnomad", sorted((IT4 / "freq/hgdp146").glob("chr*.parquet")), "grpmax", False),
                  ("HGDP", "rescue_faf95_pruned", [IT4 / "rescue/rescue_pruned.parquet"], "rescue_faf95_pruned", False),
                  ("HGDP", "rescue_point_af_pruned", [IT4 / "rescue/rescue_pruned.parquet"], "rescue_point_af_pruned", False)]
        fit = emulation_fit()
        for cohort, cond, paths, rule, lso in inputs:
            c = attach_scores(candidate_rows(paths, rule, lso, th), s, in_db, in_am, cut)
            emu = cohort == "1KG"
            if emu:
                info = add_lso_emulation(c, pop_of[cohort], fit)
                print(f"own-genome emulation: {info}", flush=True)
                if not info["maxaf_reproduced"]:
                    raise SystemExit("the 13-column maximum does not reproduce maxaf_source")
            cnt = per_background_counts(c, cut, emu)
            stage += ratio_rows(cnt, pop_of[cohort], pairs[cohort], cohort, cond, emu, reps, rng_s)
            recall += recall_rows(c, cat, s, pop_of[cohort], pairs[cohort], cohort, cond, emu, reps, rng_r,
                                  check if cond == "gnomad" else None)
            print(f"{cohort} {cond}: {len(c):,} candidate rows, {c.background_id.nunique()} backgrounds", flush=True)
        tables["it5_stage_ratio"], tables["it5_predictor_recall"] = pd.DataFrame(stage), pd.DataFrame(recall)
        # regression check: first-catalogue predictor recall@1 on the gnomad condition reproduces fig5_vep_only (iteration 3)
        old = pd.read_csv(ROOT / "source_data/fig5_vep_only.tsv", sep="\t")
        chk = pd.DataFrame(check).merge(old[old.k == 1], on=["group", "predictor"], suffixes=("", "_it3"))
        dev = float((chk.recall - chk.recall_it3).abs().max())
        print(f"check: first-catalogue recall@1 vs fig5_vep_only, max |difference| = {dev:.2e} over {len(chk)} cells", flush=True)
        if dev > 1e-12:
            print(chk.assign(dev=(chk.recall - chk.recall_it3).abs()).sort_values("dev").tail(8).to_string(), flush=True)
            raise SystemExit("predictor recall does not reproduce iteration 3")

    if not a.skip_refsize:
        rng_z = bs.stream("it5_refsize_recall", seed)
        ns = [0, 10, 100, 1000, 10000]
        rows = []
        for pop in cfg3["populations_1kg"]:
            dec = causal_decisions(pop, cat, th)
            pns = ns + [FULL_N[pop]]
            filt = {n: int((~dec[n].astype(bool)).sum()) for n in pns if n}
            print(f"{pop}: causal variants filtered by the size-N reference {filt}", flush=True)
            rows += exomiser_refsize(pop, cat, dec, pns, reps, rng_z)
            rows += predictor_refsize(pop, cat, dec, s, pns, th, reps, rng_z)
        tables["it5_refsize_recall"] = pd.DataFrame(rows)

    for name, df in tables.items():
        errs = contracts.validate(name, df, cfg3)
        if errs:
            raise SystemExit("\n".join(errs))
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False)
        print(f"{name}: {len(df)} rows", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
