#!/usr/bin/env python3
"""Supplementary Tables 1 and 2 of the iteration-5 manuscript, from tracked inputs only, with reader-facing column names.

  Table 1  the 300 diseases: gene, disease, causal variant, ClinVar record, inheritance, consequence, organ system
  Table 2  every recall comparison: population or group against its reference, by prioritisation tool, frequency rule and rank
           (difference, 95% bootstrap interval, minimum detectable difference, Holm-adjusted p and verdict), and the
           local-panel gains beyond the controls

    uv run python scripts/it5/supp_tables.py --out manuscript/<release>/supplement
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.config import iteration3, iteration4  # noqa: E402

NAMES = {"OCE": "Oceanian", "BIA": "Biaka", "MBU": "Mbuti", "AMZ": "Indigenous Amazonian",
         "HYRI": "Yoruba (HGDP)", "HAN": "Han", "FRA": "French", "HYRI+HAN+FRA": "all controls"}
COHORT = {"1KG": "in gnomAD (1000 Genomes)", "HGDP": "absent from gnomAD (HGDP)"}
RULE = {"global": "global AF", "grpmax": "group maximum", "faf95": "filtering AF (95%)",
        "rescue_faf95_pruned": "gnomAD + local panel, calibrated rule", "rescue_point_af_pruned": "gnomAD + local panel, naive rule"}
METRIC = {"gene": "causal gene", "disease_strict": "correct disease (strict)"}
TOOL_METRIC = {"Exomiser": "gene", "LIRICAL": "gene", "DeepRare": "disease_strict"}
EXCLUDED = None        # an exploratory HGDP group (six genomes) is not part of the manuscript (decision 2026-12-06)


def table1() -> pd.DataFrame:
    c = pd.read_csv(ROOT / "data/manifests/it4/catalogue_union_v2_v3.tsv", sep="\t", dtype=str)
    out = pd.DataFrame({
        "Gene": c.gene,
        "Disease": c.disease_name,
        "Disease identifiers": c.disease_ids,
        "Causal variant (GRCh38)": c.variant_key,
        "ClinVar variation ID": c.clinvar_variation_id,
        "ClinVar significance": c.clinical_significance.str.replace("_", " "),
        "Inheritance": c.inheritance_model.str.replace("_", " "),
        "Genotype placed": c.spike_genotype,
        "Consequence": c.consequence,
        "Primary organ system": c.primary_hpo_branch_label.str[0].str.upper() + c.primary_hpo_branch_label.str[1:],
        "Phenotype terms": c.n_disease_hpo_terms,
    })
    return out.sort_values(["Gene", "Disease"]).reset_index(drop=True)


def table2() -> pd.DataFrame:
    rc = pd.read_csv(ROOT / "source_data/it5_recall_contrast.tsv", sep="\t")
    rc = rc[(rc.analysis_set == "union") & rc.k.isin([1, 5]) & (rc.metric == rc.tool.map(TOOL_METRIC)) & (rc.group != EXCLUDED)]
    a = pd.DataFrame({
        "Comparison": "recall difference",
        "Populations": rc.cohort.map(COHORT),
        "Population or group": rc.group.map(lambda g: NAMES.get(g, g)),
        "Reference": rc.reference.map(lambda g: NAMES.get(g, g)),
        "Prioritisation tool": rc.tool,
        "Scored as": rc.metric.map(METRIC),
        "Frequency rule": rc.rule.map(lambda r: RULE.get(r, r)),
        "Rank": rc.k,
        "Diseases": rc.n_diseases,
        "Genomes": rc.n_backgrounds,
        "Difference": rc.difference.round(4),
        "95% CI low": rc.ci_low.round(4),
        "95% CI high": rc.ci_high.round(4),
        "Minimum detectable difference": rc.mdd.round(4),
        "Holm-adjusted p (primary comparisons)": rc.p_holm.where(rc.family == "primary").round(4),
        "Verdict": rc.verdict.str.replace("_", " "),
    })
    rr = pd.read_csv(ROOT / "source_data/it5_rescue_recall.tsv", sep="\t")
    rr = rr[(rr.analysis_set == "union") & rr.k.isin([1, 5]) & (rr.metric == "gene") & (rr.group != EXCLUDED)]
    b = pd.DataFrame({
        "Comparison": "local panel: gain beyond the controls' gain",
        "Populations": rr.cohort.map(COHORT),
        "Population or group": rr.group.map(lambda g: NAMES.get(g, g)),
        "Reference": rr.reference.map(lambda g: NAMES.get(g, g)),
        "Prioritisation tool": rr.tool,
        "Scored as": rr.metric.map(METRIC),
        "Frequency rule": rr.rescue_rule.map(lambda r: RULE.get(r, r)),
        "Rank": rr.k,
        "Diseases": rr.n_diseases,
        "Genomes": rr.n_backgrounds,
        "Difference": rr.did_vs_reference.round(4),
        "95% CI low": rr.did_ci_low.round(4),
        "95% CI high": rr.did_ci_high.round(4),
    })
    out = pd.concat([a, b], ignore_index=True)
    order = {"recall difference": 0}
    return out.sort_values(["Comparison", "Populations", "Prioritisation tool", "Frequency rule", "Rank", "Population or group"],
                           key=lambda s: s.map(order).fillna(1) if s.name == "Comparison" else s).reset_index(drop=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    iteration3(), iteration4()                      # configuration must load (same environment as the figures)
    a.out.mkdir(parents=True, exist_ok=True)
    t1, t2 = table1(), table2()
    assert len(t1) == 300, f"expected 300 diseases, found {len(t1)}"
    assert set(t2.Diseases.dropna().astype(int)) == {300}, "every comparison must rest on the 300 diseases"
    t1.to_csv(a.out / "Supplementary_Table_1_diseases.tsv", sep="\t", index=False)
    t2.to_csv(a.out / "Supplementary_Table_2_comparisons.tsv", sep="\t", index=False)
    print(f"Table 1: {len(t1)} diseases; Table 2: {len(t2)} comparisons -> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
