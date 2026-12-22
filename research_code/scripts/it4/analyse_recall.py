#!/usr/bin/env python3
"""Iteration-4 recall tables: recall by frequency rule, paired population contrasts, rescue recall.

Definitions are in docs/iteration4/design.md; every interval is from src/equip_rd/bootstrap.py
(paired over shared diseases, backgrounds resampled per side, one stream per table).

  it4_recall_by_rule    recall@k per group, tool, metric and frequency rule (1000 Genomes with
                        leave-self-out; HGDP as-is; the iteration-3 rescue as rule rescue_point_af_unpruned)
  it4_recall_contrast   group minus its reference at recall@1 and @5: 1000 Genomes vs CEU; HGDP groups vs
                        the declared reference (iteration4.fig4_reference) and vs the pooled controls.
                        Primary family (Holm): HGDP out-of-reference groups x tools, group-max, recall@1,
                        gene level (DeepRare strict disease level), declared reference.
  it4_rescue_recall     recall@k under the rescue minus under group-max on the same backgrounds and diseases,
                        and that change minus the reference's change (difference in differences)

Analysis sets (docs/iteration4/design.md, Disease sets): v2 (catalogue v2, post hoc robustness on iteration-3 runs; its own Holm
family, labelled primary_v2_posthoc), v3 (catalogue v3), union (v2 + v3, pre-registered primary; Holm family 'primary'). A tool and
condition enters the union only if it was run on both catalogues (so DeepRare and the iteration-3 rescue are v2 only). Exploratory
groups are shown with intervals, never in a Holm family. Work packages not yet ranked are skipped with a message.

    uv run python scripts/it4/analyse_recall.py --out results/source_data
    uv run python scripts/it4/analyse_recall.py --iteration 5 --out results/source_data   # it5_* tables (docs/iteration5/design.md)

--iteration 5 adds LIRICAL on the 1000 Genomes backgrounds for catalogue v3 (data/interim/it5/wp_v3_1kg_grpmax) and DeepRare on
catalogue v3 (data/interim/it5/deeprare_v3_*), so both enter the union; it writes it5_recall_by_rule, it5_recall_contrast and
it5_rescue_recall with their own bootstrap streams. The pre-registered Holm family is unchanged: DeepRare contrasts are 'secondary'.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd import bootstrap as bs  # noqa: E402
from equip_rd import it4_runs as R  # noqa: E402
from equip_rd.config import iteration3, iteration4  # noqa: E402
from equip_rd.figures import contracts  # noqa: E402

IT4 = ROOT / "data/interim/it4"
# (work package, cohort, rule override); rule None = the rules in runs.tsv
EXOMISER_WPS = [("wp_fig2_main", "1KG", None), ("wp_fig4_main", "HGDP", None), ("wp_fig4_rescue", "HGDP", "rescue_point_af_unpruned"),
                (IT4 / "wp_it4_v3_1kg", "1KG", None), (IT4 / "wp_it4_v3_hgdp", "HGDP", None),
                (IT4 / "wp_it4_rescue", "HGDP", None)]
LIRICAL_WPS = [("wp_fig2_main", "1KG"), ("wp_fig4_main", "HGDP"), (IT4 / "wp_it4_v3_hgdp", "HGDP")]
CATALOGUES = {"v2": ROOT / "data/manifests/it3/catalogue_v2/causal_variants_it3_catalogue_v2.tsv",
              "v3": ROOT / "data/manifests/it4/catalogue_v3/causal_variants_it4_catalogue_v3.tsv"}
def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, (len(p) - i) * p[j])
        adj[j] = min(1.0, running)
    return adj


def p_boot(boots: np.ndarray) -> float:
    b = boots[~np.isnan(boots)]
    return float(min(1.0, max(2 * min((b <= 0).mean(), (b >= 0).mean()), 1 / len(b))))


def verdict(lo: float, hi: float, margin: float) -> str:
    if lo > -margin and hi < margin:
        return "equivalent"
    if hi < 0:
        return "lower"
    if lo > 0:
        return "higher"
    return "not_resolved"


def _try(f, *args, label=""):
    try:
        return f(*args)
    except FileNotFoundError:
        print(f"skipped (not ranked yet): {label}", flush=True)
        return None


IT5 = ROOT / "data/interim/it5"
IT5_LIRICAL_WPS = [(IT5 / "wp_v3_1kg_grpmax", "1KG")]
IT5_DEEPRARE_ARMS = [("core_v3", "1KG"), ("hgdp_v3", "HGDP")]


def load_all(iteration: int = 4) -> pd.DataFrame:
    """Every ranked case, one row per gene x background x condition x tool x metric, with its catalogue."""
    frames = []
    for wp, cohort, rule in EXOMISER_WPS:
        for metric in ("gene", "variant"):
            d = _try(R.exomiser, wp, metric, label=f"Exomiser {wp}")
            if d is not None:
                frames.append(d.assign(cohort=cohort, **({"rule": rule} if rule else {})))
    for wp, cohort in LIRICAL_WPS + (IT5_LIRICAL_WPS if iteration >= 5 else []):
        d = _try(R.lirical, wp, label=f"LIRICAL {wp}")
        if d is not None:
            frames.append(d.assign(cohort=cohort))
    v2_arms = (("core", "1KG"), ("hgdp", "HGDP")) if iteration < 5 else (("core_sonnet", "1KG"), ("hgdp_sonnet", "HGDP"))
    for arm, cohort in v2_arms:          # iteration 5: one judge (claude-sonnet-5-5) for both catalogues
        for level in ("strict", "lenient"):
            d = _try(R.deeprare, arm, level, label=f"DeepRare {arm}")
            if d is not None:
                frames.append(d.assign(cohort=cohort))
    if iteration >= 5:
        for arm, cohort in IT5_DEEPRARE_ARMS:
            scored = R.DEEPRARE[arm]          # a partly generated or partly judged arm never enters the tables
            n_cases = len(json.loads((scored.parent / "cases.json").read_text())) if (scored.parent / "cases.json").exists() else 0
            n_scored = sum(1 for _ in open(scored)) - 1 if scored.exists() else 0
            if n_cases == 0 or n_scored < n_cases:
                print(f"DeepRare {arm}: {n_scored}/{n_cases} cases scored; arm left out until complete", flush=True)
                continue
            for level in ("strict", "lenient"):
                d = _try(R.deeprare, arm, level, label=f"DeepRare {arm}")
                if d is not None:
                    frames.append(d.assign(cohort=cohort))
    d = pd.concat(frames, ignore_index=True)
    keep = ["cohort", "population", "background_id", "gene", "tool", "metric", "rule", "lso"] + [f"hit_{k}" for k in R.KS]
    d = d[[c for c in keep if c in d.columns]]
    d = d[(d.cohort == "HGDP") | (d.lso == "1")]                # 1000 Genomes: leave-self-out arm (primary)
    d = d.dropna(subset=["hit_1"], how="all")
    cat = {g: name for name, p in CATALOGUES.items() for g in pd.read_csv(p, sep="\t", usecols=["gene"]).gene}
    d["catalogue"] = d.gene.map(cat)
    assert d.catalogue.notna().all(), "gene outside catalogues v2/v3"
    return d


def analysis_sets(d: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """v2, v3 and union; a (cohort, tool, metric, rule) condition enters the union only if both catalogues were run."""
    key = ["cohort", "tool", "metric", "rule"]
    both = d.groupby(key).catalogue.nunique()
    both = both[both == 2].reset_index()[key]
    union = d.merge(both, on=key)
    return {"v2": d[d.catalogue == "v2"], "v3": d[d.catalogue == "v3"], "union": union}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(ROOT / "results/source_data"))
    ap.add_argument("--iteration", type=int, choices=(4, 5), default=4)
    a = ap.parse_args()
    pre = f"it{a.iteration}_"
    cfg3, cfg4 = iteration3(), iteration4()
    reps, seed = int(cfg4["bootstrap"]["replicates"]), int(cfg4["bootstrap"]["seed"])
    alpha, power = float(cfg4["power"]["alpha"]), float(cfg4["power"]["power"])
    margin = float(cfg3["deeprare_scaleup"]["equivalence_margin_recall_at_1"])
    oor, ctrl = list(cfg3["out_of_reference_groups"]), list(cfg3["same_callset_controls"])
    added = list(cfg4["out_of_reference_groups_added"])           # exploratory groups: never in a Holm family
    declared = {g: list(v) for g, v in cfg4["fig4_reference"].items()}
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    sets = analysis_sets(load_all(a.iteration))
    rng_rule, rng_con, rng_res = (bs.stream(pre + n, seed) for n in ("recall_by_rule", "recall_contrast", "rescue_recall"))
    by_rule, contrast, rescue = [], [], []

    for aset, d in sets.items():
        if d.empty:
            continue
        genes = sorted(d.gene.unique())
        conds = d.groupby(["cohort", "tool", "metric", "rule"], observed=True)

        # recall by rule -----------------------------------------------------------------------
        for (cohort, tool, metric, rule), c in conds:
            for g, cg in c.groupby("population"):
                for k in R.KS:
                    if f"hit_{k}" not in cg or cg[f"hit_{k}"].isna().all():
                        continue
                    h = R.hit_matrix(cg, k, genes)
                    m, lo, hi = bs.crossed_mean(h, reps, rng_rule)
                    by_rule.append(dict(analysis_set=aset, cohort=cohort, group=g, tool=tool, metric=metric, rule=rule, k=k,
                                        n_backgrounds=h.shape[0], n_diseases=int((~np.isnan(h)).any(axis=0).sum()),
                                        recall=m, ci_low=lo, ci_high=hi))

        # contrasts ------------------------------------------------------------------------------
        rows = []
        for (cohort, tool, metric, rule), c in conds:
            if cohort == "1KG":
                pairs = [(g, ["CEU"]) for g in cfg3["populations_1kg"] if g != "CEU"]
            else:
                grp = oor + added
                pairs = [(g, declared[g]) for g in grp] + [(g, ctrl) for g in grp if declared[g] != ctrl]
            for g, ref in pairs:
                for k in (1, 5):
                    if f"hit_{k}" not in c or c[f"hit_{k}"].isna().all():
                        continue
                    h1 = R.hit_matrix(c[c.population == g], k, genes)
                    h0 = R.hit_matrix(c[c.population.isin(ref)], k, genes)
                    if not h1.size or not h0.size:
                        continue
                    diff, lo, hi, boots = bs.crossed_diff(h1, h0, reps, rng_con, return_boots=True)
                    primary = (cohort == "HGDP" and g in oor and rule == "grpmax" and k == 1 and ref == declared.get(g)
                               and metric in ("gene", "disease_strict"))
                    if a.iteration >= 5 and tool == "DeepRare" and aset != "v2":
                        primary = False        # iteration5 design: the pre-registered Holm family is unchanged
                    fam = ("primary" if aset == "union" else "primary_v2_posthoc" if aset == "v2" else "secondary") if primary else "secondary"
                    rows.append(dict(analysis_set=aset, cohort=cohort, group=g, tool=tool, metric=metric, rule=rule, k=k,
                                     n_backgrounds=h1.shape[0], n_diseases=int((~np.isnan(h1)).any(axis=0).sum()),
                                     reference="+".join(ref), difference=diff, ci_low=lo, ci_high=hi,
                                     mdd=bs.mdd(boots, alpha, power), p_boot=p_boot(boots), family=fam, p_holm=np.nan,
                                     verdict=verdict(lo, hi, margin)))
        cs = pd.DataFrame(rows)
        for fam in ("primary", "primary_v2_posthoc"):
            m = cs.family == fam
            if m.any():
                cs.loc[m, "p_holm"] = holm(cs.loc[m, "p_boot"].to_numpy(float))
        contrast.append(cs)

        # rescue recall --------------------------------------------------------------------------
        hg = d[(d.cohort == "HGDP") & (d.tool == "Exomiser")]
        for metric in ("gene", "variant"):
            base = hg[(hg.metric == metric) & (hg.rule == "grpmax")]
            for rule in sorted(set(hg.rule) & set(contracts.IT4_RESCUE_RULES)):
                resc = hg[(hg.metric == metric) & (hg.rule == rule)]
                for g in oor + added + ctrl:
                    ref = declared.get(g)
                    bgs = sorted(set(base[base.population == g].background_id) & set(resc[resc.population == g].background_id))
                    if not bgs:
                        continue
                    for k in (1, 5):
                        h1a = R.hit_matrix(resc[resc.population == g], k, genes, bgs)
                        h1b = R.hit_matrix(base[base.population == g], k, genes, bgs)
                        ch, lo, hi = bs.crossed_mean(h1a - h1b, reps, rng_res)
                        row = dict(analysis_set=aset, cohort="HGDP", group=g, tool="Exomiser", metric=metric, k=k,
                                   n_backgrounds=h1a.shape[0], n_diseases=len(genes), rescue_rule=rule,
                                   reference="+".join(ref) if ref else "none", change=ch, ci_low=lo, ci_high=hi,
                                   did_vs_reference=np.nan, did_ci_low=np.nan, did_ci_high=np.nan)
                        if ref:
                            rb = sorted(set(base[base.population.isin(ref)].background_id)
                                        & set(resc[resc.population.isin(ref)].background_id))
                            h0a = R.hit_matrix(resc[resc.population.isin(ref)], k, genes, rb)
                            h0b = R.hit_matrix(base[base.population.isin(ref)], k, genes, rb)
                            dd, dlo, dhi = bs.did(h1a, h1b, h0a, h0b, reps, rng_res)
                            row.update(did_vs_reference=dd, did_ci_low=dlo, did_ci_high=dhi)
                        rescue.append(row)

    tables = ((pre + "recall_by_rule", pd.DataFrame(by_rule)), (pre + "recall_contrast", pd.concat(contrast, ignore_index=True)),
              (pre + "rescue_recall", pd.DataFrame(rescue)))
    for name, df in tables:
        errs = contracts.validate(name, df, cfg3)
        if errs:
            raise SystemExit("\n".join(errs))
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False)
        print(f"{name}: {len(df)} rows ({df.groupby('analysis_set').size().to_dict()})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
