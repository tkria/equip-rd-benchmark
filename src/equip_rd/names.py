"""Plain names of the source-data tables (data/source_data/) and the names the figure code and the manuscript use.

The figure code (equip_rd.figures, copied unchanged from the research repository) refers to tables by their original
names; scripts/make_figures.py reads the plain-named files and hands them over under the original names.
"""

SOURCE_DATA = {
    "candidate_ratio_by_population": "fig2_disparity",
    "candidate_counts_by_stage": "fig2_funnel",
    "reference_size_recall_first_100_diseases": "fig3_recall",
    "reference_size_candidates": "it4_fig3_burden",
    "reference_size_predictor_candidates": "it4_fig3_predictor",
    "recall_by_rule_fig1_table_s3": "it4_recall_by_rule",
    "local_panel_candidates": "it4_rescue_burden",
    "local_panel_risk_model": "it4_rescue_harm_analytic",
    "local_panel_clinvar_removal": "it4_rescue_harm_clinvar",
    "diseases_by_organ_system": "it5_catalogue_branches",
    "diseases_by_stratum": "it5_catalogue_strata",
    "predictor_recall": "it5_predictor_recall",
    "recall_by_rule": "it5_recall_by_rule",
    "recall_differences": "it5_recall_contrast",
    "reference_size_recall": "it5_refsize_recall",
    "local_panel_recall": "it5_rescue_recall",
    "predictor_candidate_ratio": "it5_stage_ratio",
}
ORIGINAL = {v: k for k, v in SOURCE_DATA.items()}

# Output names of the figures (the figure code's internal name -> the paper's numbering)
FIGURES = {"it5_fig1": "fig1", "it5_fig2": "fig2", "it5_fig3": "fig3", "it5_supp3": "figS1", "it5_supp4": "figS2",
           "it5_supp2": "figS3", "it5_supp5": "figS4"}
