"""Source-data contracts: one schema per table behind every figure panel.

A contract fixes the table name, its columns, their kinds and their allowed values or ranges.
Allowed categorical values come from ``configs/poc.yaml`` (never restated here). Both the mock
generator and the real pipeline write these tables; :func:`validate` is the single check both
must pass, so the plotting code can trust its input.

Tables are tab-separated, one file per table: ``<source_data>/<table>.tsv``. Missing values
are written as empty cells and read as NaN; a confidence bound that was not computed is NaN,
never 0.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from equip_rd.config import iteration3

STAGES = ("intrinsic", "frequency", "predictor_no_af", "predictor_af_input")
PREDICTOR_CLASSES = ("af_input", "no_af", "training_informed")
CONTEXTS = ("standalone", "augmenting")
METRICS = ("gene", "variant")
CONSEQUENCES = ("missense", "nonsense")
REPRESENTATION = ("represented", "not_represented")
RESCUE_CONDITIONS = ("gnomad_only", "gnomad_plus_local")


@dataclass(frozen=True)
class Column:
    name: str
    kind: str                      # "str" | "float" | "int" | "bool"
    allowed: tuple | None = None   # categorical values
    lo: float | None = None        # inclusive numeric bounds
    hi: float | None = None
    nullable: bool = False


def _ci() -> list[Column]:
    return [Column("ci_low", "float", nullable=True), Column("ci_high", "float", nullable=True)]


def contracts(cfg: dict | None = None) -> dict[str, list[Column]]:
    cfg = cfg or iteration3()
    pops = tuple(cfg["populations_1kg"])
    ref = cfg["ratio_reference_population"]
    non_ref = tuple(p for p in pops if p != ref)
    rules = tuple(cfg["frequency_rules"])
    oor = tuple(cfg["out_of_reference_groups"])
    controls = tuple(cfg["same_callset_controls"])
    tools = tuple(cfg["ranking_tools"])
    pheno = tuple(cfg["phenotype_only_reference"])
    predictors = tuple(cfg["predictors"])
    ks = tuple(cfg["recall_k"])
    return {
        # Fig 2 ------------------------------------------------------------------
        "fig2_funnel": [
            Column("population", "str", pops), Column("rule", "str", rules),
            Column("stage", "str", STAGES), Column("median_candidates", "float", lo=0)],
        "fig2_disparity": [
            Column("population", "str", non_ref), Column("rule", "str", rules),
            Column("stage", "str", STAGES), Column("ratio_vs_ref", "float", lo=0), *_ci()],
        "fig2_predictor_shift": [
            Column("population", "str", non_ref), Column("predictor", "str", predictors),
            Column("predictor_class", "str", PREDICTOR_CLASSES),
            Column("delta_log2_ratio", "float"), *_ci()],
        "fig2_recall": [
            Column("population", "str", pops), Column("tool", "str", tools),
            Column("metric", "str", METRICS), Column("k", "int", ks),
            Column("recall", "float", lo=0, hi=1), *_ci()],
        "fig2_phenotype_only": [
            Column("tool", "str", pheno), Column("k", "int", ks), Column("recall", "float", lo=0, hi=1)],
        # Fig 3 ------------------------------------------------------------------
        "fig3_burden": [
            Column("population", "str", pops), Column("context", "str", CONTEXTS),
            Column("n", "int", lo=0), Column("is_full", "bool"),
            Column("relative_burden", "float", lo=0), *_ci()],
        "fig3_frequency_error": [
            Column("population", "str", pops), Column("n", "int", lo=1),
            Column("misclassification", "float", lo=0, hi=1), Column("expected", "float", lo=0, hi=1)],
        "fig3_predictor": [
            Column("population", "str", pops), Column("n", "int", lo=0), Column("predictor", "str", predictors),
            Column("predictor_class", "str", PREDICTOR_CLASSES), Column("relative_burden", "float", lo=0)],
        "fig3_recall": [
            Column("population", "str", pops), Column("n", "int", lo=0), Column("is_full", "bool"),
            Column("tool", "str", tools), Column("recall_at_1", "float", lo=0, hi=1), *_ci()],
        # Fig 4 ------------------------------------------------------------------
        "fig4_residual": [
            Column("group", "str", oor + controls), Column("rule", "str", rules),
            Column("pct_surviving", "float", lo=0, hi=100), *_ci()],
        "fig4_recall_difference": [
            Column("group", "str", oor), Column("tool", "str", tools), Column("metric", "str", METRICS),
            Column("difference", "float", lo=-1, hi=1), *_ci()],
        "fig4_rescue": [
            Column("group", "str", oor), Column("condition", "str", RESCUE_CONDITIONS),
            Column("local_n", "int", lo=0), Column("pct_surviving", "float", lo=0, hi=100), *_ci()],
        "fig4_distance": [
            Column("group", "str", oor + controls), Column("distance_to_reference", "float", lo=0),
            Column("pct_surviving_grpmax", "float", lo=0, hi=100)],
        # Fig 5 ------------------------------------------------------------------
        "fig5_did": [
            Column("population", "str", tuple(p for p in pops if p != ref) + oor),
            Column("representation", "str", REPRESENTATION), Column("did", "float"), *_ci()],
        "fig5_amplification": [
            Column("predictor", "str", predictors), Column("predictor_class", "str", PREDICTOR_CLASSES),
            Column("representation", "str", REPRESENTATION), Column("amplification", "float", lo=0), *_ci()],
        "fig5_branch": [
            Column("predictor", "str", predictors), Column("hpo_branch", "str"),
            Column("consequence", "str", CONSEQUENCES), Column("shift", "float"),
            Column("n_diseases", "int", lo=0)],
        "fig5_vep_only": [
            Column("group", "str", tuple(pops) + oor + controls + ("CONTROLS",)), Column("predictor", "str", predictors),
            Column("k", "int", (1, 5)), Column("n_diseases", "int", lo=1), Column("recall", "float", lo=0, hi=1), *_ci()],
        "fig5_recompute": [
            Column("condition", "str"), Column("group", "str", oor + controls + pops),
            Column("mean_shift", "float"), *_ci()],
        # Supplementary ----------------------------------------------------------
        "supp_threshold": [
            Column("population", "str", pops), Column("rule", "str", rules),
            Column("threshold", "float", lo=0, hi=1), Column("median_candidates", "float", lo=0),
            Column("causal_retention", "float", lo=0, hi=1)],
        "supp_threshold_floor": [
            Column("component", "str"), Column("floor_af", "float", lo=0, hi=1)],
        "supp_faf": [
            Column("population", "str", pops), Column("rule", "str", rules),
            Column("median_candidates", "float", lo=0)],
        "supp_lso": [
            Column("population", "str", pops), Column("delta_candidates", "float"), *_ci()],
        "supp_profile": [
            Column("population", "str", pops), Column("profile", "str", ("sampled", "full")),
            Column("k", "int", ks), Column("recall", "float", lo=0, hi=1), *_ci()],
        "supp_strata": [
            Column("stratum_type", "str", ("stratum", "hpo_branch")), Column("stratum", "str"),
            Column("n_diseases", "int", lo=1), Column("recall_at_1", "float", lo=0, hi=1), *_ci()],
        "supp_decomposition": [
            Column("population", "str", non_ref), Column("rule", "str", rules),
            Column("stage", "str", ("frequency", "predictor_no_af")), Column("forward", "float"),
            Column("reverse", "float"), Column("mean_of_orders", "float")],
        "supp_within_tool": [
            Column("population", "str", pops), Column("tool", "str", tools), Column("contrast", "float", lo=-1, hi=1),
            Column("contrast_vs_ref", "float", lo=-1, hi=1), Column("ci_low", "float", nullable=True), Column("ci_high", "float", nullable=True)],
        "supp_membership": [
            Column("population", "str"), Column("cohort", "str", ("1KG", "HGDP")),
            Column("statistic", "float", lo=0, hi=1), *_ci()],
    }


# Tables that describe the real case pool; never mocked.
REAL_ONLY = {
    "catalogue_pool_branches": [
        Column("hpo_branch_id", "str"), Column("hpo_branch_label", "str"),
        Column("n_diseases_primary", "int", lo=0), Column("n_diseases_preview", "int", lo=0)],
    "catalogue_pool_strata": [
        Column("inheritance", "str", ("AD", "AR")), Column("consequence", "str", CONSEQUENCES),
        Column("n_genes_pool", "int", lo=0), Column("n_preview", "int", lo=0)],
}


IT4_METRICS = ("gene", "variant", "disease_strict", "disease_lenient")
IT4_COHORTS = ("1KG", "HGDP")
IT4_ANALYSIS_SETS = ("v2", "v3", "union")
IT4_VERDICTS = ("equivalent", "lower", "higher", "not_resolved")
IT4_RESCUE_RULES = ("rescue_point_af_unpruned", "rescue_point_af_pruned", "rescue_faf95_pruned")
IT4_DOMAINS = ("within_domain", "out_of_domain_retained", "out_of_domain_removed")


def it4_contracts(cfg: dict | None = None) -> dict[str, list[Column]]:
    """Tables added in iteration 4 (docs/iteration4/design.md). Iteration-3 tables are unchanged."""
    from equip_rd.config import iteration4
    cfg = cfg or iteration3()
    cfg4 = iteration4()
    pops = tuple(cfg["populations_1kg"])
    groups = (pops + tuple(cfg["out_of_reference_groups"]) + tuple(cfg4["out_of_reference_groups_added"])
              + tuple(cfg["same_callset_controls"]))
    rules = tuple(cfg["frequency_rules"]) + IT4_RESCUE_RULES
    tools = tuple(cfg["ranking_tools"])
    common = [Column("analysis_set", "str", IT4_ANALYSIS_SETS), Column("cohort", "str", IT4_COHORTS),
              Column("group", "str", groups), Column("tool", "str", tools), Column("metric", "str", IT4_METRICS),
              Column("rule", "str", rules), Column("k", "int", (1, 5, 10)),
              Column("n_backgrounds", "int", lo=1), Column("n_diseases", "int", lo=1)]
    return {
        "it4_recall_by_rule": [*common, Column("recall", "float", lo=0, hi=1), *_ci()],
        "it4_recall_contrast": [
            *common, Column("reference", "str"), Column("difference", "float", lo=-1, hi=1), *_ci(),
            Column("mdd", "float", lo=0), Column("p_boot", "float", lo=0, hi=1),
            Column("family", "str", ("primary", "primary_v2_posthoc", "secondary")), Column("p_holm", "float", lo=0, hi=1, nullable=True),
            Column("verdict", "str", IT4_VERDICTS)],
        "it4_predictor_shift": [
            Column("population", "str", tuple(p for p in pops if p != cfg["ratio_reference_population"])),
            Column("rule", "str", tuple(cfg["frequency_rules"])), Column("predictor", "str", tuple(cfg["predictors"])),
            Column("predictor_class", "str", PREDICTOR_CLASSES), Column("domain", "str", IT4_DOMAINS),
            Column("delta_log2_ratio", "float"), *_ci(),
            Column("median_before", "float", lo=0), Column("median_after", "float", lo=0),
            Column("in_domain_share", "float", lo=0, hi=1)],
        "it4_fig3_burden": [
            Column("population", "str", pops), Column("context", "str", CONTEXTS),
            Column("threshold", "float", lo=0, hi=1), Column("n", "int", lo=0), Column("is_full", "bool"),
            Column("n_over_nstar", "float", lo=0), Column("relative_burden", "float", lo=0), *_ci()],
        "it4_fig3_predictor": [
            Column("population", "str", pops), Column("n", "int", lo=0), Column("predictor", "str", tuple(cfg["predictors"])),
            Column("predictor_class", "str", PREDICTOR_CLASSES), Column("domain", "str", IT4_DOMAINS),
            Column("relative_burden", "float", lo=0), *_ci()],
        "it4_burden_recall_model": [
            Column("analysis_set", "str", IT4_ANALYSIS_SETS), Column("model", "str", ("adjusted", "unadjusted")),
            Column("term", "str"), Column("estimate", "float"), *_ci(), Column("n_runs", "int", lo=1)],
        "it4_burden_recall_curve": [
            Column("analysis_set", "str", IT4_ANALYSIS_SETS), Column("cohort", "str", IT4_COHORTS),
            Column("group", "str", groups), Column("log2_candidates", "float", lo=0), Column("n_runs", "int", lo=1),
            Column("recall", "float", lo=0, hi=1)],
        "it4_threshold_recall": [
            Column("population", "str", pops), Column("rule", "str", tuple(cfg["frequency_rules"])),
            Column("threshold", "float", lo=0, hi=1), Column("k", "int", (1, 5, 10)),
            Column("n_backgrounds", "int", lo=1), Column("n_diseases", "int", lo=1),
            Column("causal_retained", "float", lo=0, hi=1), Column("mean_candidates", "float", lo=0),
            Column("recall", "float", lo=0, hi=1), *_ci(),
            Column("difference_vs_ceu", "float", lo=-1, hi=1, nullable=True),
            Column("diff_ci_low", "float", nullable=True), Column("diff_ci_high", "float", nullable=True)],
        "it4_deeprare_agreement": [
            Column("comparison", "str", ("replicate_vs_original", "sonnet_vs_haiku_per_proposal", "sonnet_vs_stored_per_case",
                                         "haiku_retest_vs_stored_per_case")),
            Column("arm", "str", ("core", "hgdp", "all")), Column("level", "str", ("strict", "lenient")),
            Column("k", "int", (0, 1, 5)), Column("n", "int", lo=1), Column("rate_a", "float", lo=0, hi=1),
            Column("rate_b", "float", lo=0, hi=1), Column("agreement", "float", lo=0, hi=1),
            Column("kappa", "float", lo=-1, hi=1, nullable=True)],
        "it4_deeprare_replicate_contrast": [
            Column("arm", "str", ("core", "hgdp")), Column("group", "str", groups), Column("reference", "str"),
            Column("level", "str", ("strict", "lenient")), Column("k", "int", (1, 5)), Column("n_diseases", "int", lo=1),
            Column("diff_original", "float", lo=-1, hi=1), Column("orig_ci_low", "float"), Column("orig_ci_high", "float"),
            Column("diff_replicate", "float", lo=-1, hi=1), Column("rep_ci_low", "float"), Column("rep_ci_high", "float"),
            Column("change", "float", lo=-2, hi=2), *_ci()],
        "it4_strata_recall": [
            Column("analysis_set", "str", IT4_ANALYSIS_SETS), Column("cohort", "str", IT4_COHORTS),
            Column("group", "str", groups), Column("stratum", "str"), Column("n_backgrounds", "int", lo=1),
            Column("n_diseases", "int", lo=1), Column("recall", "float", lo=0, hi=1), *_ci(),
            Column("reference", "str", nullable=True), Column("difference", "float", lo=-1, hi=1, nullable=True),
            Column("diff_ci_low", "float", nullable=True), Column("diff_ci_high", "float", nullable=True)],
        "it4_predictor_did": [
            Column("analysis_set", "str", IT4_ANALYSIS_SETS), Column("group", "str", groups),
            Column("reference", "str"), Column("contrast", "str", ("BayesDel_addAF-BayesDel_noAF", "ClinPred-REVEL")),
            Column("k", "int", (1, 5)), Column("n_diseases", "int", lo=1), Column("did", "float", lo=-1, hi=1), *_ci()],
        "it4_source_presence": [
            Column("group", "str", groups), Column("reference", "str"),
            Column("frequency_source", "str", ("in_source", "absent", "all")),
            Column("did", "float", lo=-1, hi=1), *_ci(), Column("share_in_source", "float", lo=0, hi=1)],
        "it4_g5b_emulation": [
            Column("group", "str", groups), Column("reference", "str"), Column("condition", "str", ("observed", "emulated", "emulated_leave_self_out")),
            Column("amplification", "float", lo=0), *_ci()],
        "it4_rescue_burden": [
            Column("group", "str", groups), Column("panel", "str", ("gnomad_only", "unpruned", "pruned", "matched", "cross_callset")),
            Column("local_rule", "str", ("none", "point_af", "faf95")), Column("panel_n", "float", lo=0),
            Column("pct_surviving", "float", lo=0, hi=100), *_ci(),
            Column("reference", "str", nullable=True), Column("drop_did", "float", nullable=True),
            Column("did_ci_low", "float", nullable=True), Column("did_ci_high", "float", nullable=True)],
        "it4_rescue_harm_analytic": [
            Column("local_rule", "str", ("point_af", "faf95")), Column("panel_n", "int", lo=1),
            Column("founder_af", "float", lo=0, hi=1), Column("p_filtered", "float", lo=0, hi=1),
            Column("min_local_ac", "int", lo=1)],
        "it4_rescue_harm_clinvar": [
            Column("group", "str", groups), Column("local_rule", "str", ("point_af", "faf95")),
            Column("n_backgrounds", "int", lo=1), Column("plp_carried_per_background", "float", lo=0),
            Column("plp_candidate_per_background", "float", lo=0), Column("plp_removed_per_background", "float", lo=0),
            Column("share_removed", "float", lo=0, hi=1, nullable=True)],
        "it4_rescue_recall": [
            *[c for c in common if c.name != "rule"], Column("rescue_rule", "str", IT4_RESCUE_RULES),
            Column("reference", "str"), Column("change", "float", lo=-1, hi=1), *_ci(),
            Column("did_vs_reference", "float", lo=-1, hi=1, nullable=True),
            Column("did_ci_low", "float", nullable=True), Column("did_ci_high", "float", nullable=True)],
    }


IT5_CONDITIONS = ("gnomad", "rescue_faf95_pruned", "rescue_point_af_pruned")
IT5_SCORES = ("observed", "emulated_own_genome_removed")


def it5_contracts(cfg: dict | None = None) -> dict[str, list[Column]]:
    """Tables added in iteration 5 (docs/iteration5/design.md). Earlier tables are unchanged."""
    from equip_rd.config import iteration4
    cfg = cfg or iteration3()
    cfg4 = iteration4()
    pops = tuple(cfg["populations_1kg"])
    groups = (pops + tuple(cfg["out_of_reference_groups"]) + tuple(cfg4["out_of_reference_groups_added"])
              + tuple(cfg["same_callset_controls"]))
    predictors = tuple(cfg["predictors"])
    it4 = it4_contracts(cfg)
    return {
        "it5_recall_by_rule": it4["it4_recall_by_rule"],
        "it5_recall_contrast": it4["it4_recall_contrast"],
        "it5_rescue_recall": it4["it4_rescue_recall"],
        "it5_catalogue_branches": [
            Column("hpo_branch_id", "str"), Column("hpo_branch_label", "str"),
            Column("n_eligible", "int", lo=0), Column("n_selected", "int", lo=0)],
        "it5_catalogue_strata": [
            Column("inheritance", "str", ("AD", "AR")), Column("consequence", "str", CONSEQUENCES),
            Column("n_eligible_genes", "int", lo=0), Column("n_selected", "int", lo=0)],
        "it5_stage_ratio": [
            Column("cohort", "str", IT4_COHORTS), Column("condition", "str", IT5_CONDITIONS),
            Column("group", "str", groups), Column("reference", "str"),
            Column("predictor", "str", ("none",) + predictors), Column("score", "str", IT5_SCORES),
            Column("domain", "str", ("all_candidates",) + IT4_DOMAINS), Column("n_backgrounds", "int", lo=1),
            Column("median_group", "float", lo=0), Column("median_reference", "float", lo=0),
            Column("ratio", "float", lo=0), *_ci(),
            Column("log2_change", "float", nullable=True), Column("change_ci_low", "float", nullable=True),
            Column("change_ci_high", "float", nullable=True)],
        "it5_predictor_recall": [
            Column("cohort", "str", IT4_COHORTS), Column("condition", "str", IT5_CONDITIONS),
            Column("group", "str", groups), Column("reference", "str"),
            Column("predictor", "str", predictors), Column("score", "str", IT5_SCORES), Column("k", "int", (1, 5)),
            Column("n_diseases", "int", lo=1), Column("n_backgrounds", "int", lo=1),
            Column("recall", "float", lo=0, hi=1), *_ci(),
            Column("difference", "float", lo=-1, hi=1, nullable=True), Column("diff_ci_low", "float", nullable=True),
            Column("diff_ci_high", "float", nullable=True)],
        "it5_refsize_recall": [
            Column("population", "str", pops), Column("n", "int", lo=0), Column("is_full", "bool"),
            Column("tool", "str", ("Exomiser",) + tuple(f"predictor:{p}" for p in predictors)), Column("k", "int", (1, 5)),
            Column("n_diseases", "int", lo=1), Column("n_backgrounds", "int", lo=1),
            Column("n_causal_filtered", "int", lo=0), Column("recall", "float", lo=0, hi=1), *_ci()],
    }


def _check_column(df: pd.DataFrame, col: Column) -> list[str]:
    if col.name not in df.columns:
        return [f"missing column {col.name}"]
    s = df[col.name]
    errors = []
    if s.isna().any() and not col.nullable:
        errors.append(f"{col.name}: {int(s.isna().sum())} missing values")
    present = s.dropna()
    if col.kind in ("float", "int"):
        values = pd.to_numeric(present, errors="coerce")
        if values.isna().any():
            errors.append(f"{col.name}: non-numeric values")
        if col.kind == "int" and not np.all(np.mod(values.dropna(), 1) == 0):
            errors.append(f"{col.name}: non-integer values")
        if col.lo is not None and (values < col.lo).any():
            errors.append(f"{col.name}: values below {col.lo}")
        if col.hi is not None and (values > col.hi).any():
            errors.append(f"{col.name}: values above {col.hi}")
    elif col.kind == "bool":
        bad = set(present.astype(str)) - {"True", "False"}
        if bad:
            errors.append(f"{col.name}: non-boolean values {sorted(bad)}")
    if col.allowed is not None:
        allowed = {str(a) for a in col.allowed}
        bad = set(present.astype(str)) - allowed
        if bad:
            errors.append(f"{col.name}: values outside contract {sorted(bad)}")
    return errors


def validate(name: str, df: pd.DataFrame, cfg: dict | None = None) -> list[str]:
    schema = {**contracts(cfg), **REAL_ONLY}
    if name.startswith("it4_"):
        schema.update(it4_contracts(cfg))
    if name.startswith("it5_"):
        schema.update(it5_contracts(cfg))
    if name not in schema:
        return [f"unknown table {name}"]
    errors = []
    for col in schema[name]:
        errors.extend(f"{name}: {e}" for e in _check_column(df, col))
    extra = set(df.columns) - {c.name for c in schema[name]}
    if extra:
        errors.append(f"{name}: undeclared columns {sorted(extra)}")
    if df.empty:
        errors.append(f"{name}: no rows")
    return errors


OPTIONAL = {"fig5_recompute", "fig5_vep_only", "supp_profile", "supp_strata"}      # conditional on gate G5; a panel is drawn as "not run" when the table is absent


def load(source_dir: Path, names: list[str], cfg: dict | None = None) -> dict[str, pd.DataFrame]:
    """Read and validate tables; any contract violation is an error, never a silent skip.
    Only tables in OPTIONAL may be absent, and only when no mock manifest is present."""
    tables, errors = {}, []
    for name in names:
        path = Path(source_dir) / f"{name}.tsv"
        if not path.exists() and name in OPTIONAL and not is_mock(source_dir):
            continue
        if not path.exists():
            errors.append(f"{name}: missing file {path}")
            continue
        df = pd.read_csv(path, sep="\t")
        errors.extend(validate(name, df, cfg))
        tables[name] = df
    if errors:
        raise ValueError("source-data contract violations:\n  " + "\n  ".join(errors))
    return tables


def is_mock(source_dir: Path) -> bool:
    return (Path(source_dir) / "MOCK_MANIFEST.json").exists()
