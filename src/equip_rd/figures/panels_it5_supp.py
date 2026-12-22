"""Iteration-5 supplementary figures in the publication style (style_pub). Drawing only, from tracked source-data tables; no
result number is typed here.

  it5_supp1  a diseases by inheritance and consequence   b genomes per population
  it5_supp2  candidates against reference size at three thresholds; the group's genomes alone or added to the other groups
  it5_supp3  predictor stage in full: all five predictors against reference size; BayesDel with allele frequency with each
             genome's own alleles removed; out-of-scope candidates kept; recall at rank 5
  it5_supp4  recall at ranks 1 and 5 for each prioritisation tool under each frequency rule, every population
  it5_supp5  local panel in detail: equal panel size; unrelated against all members; controls with a panel from another
             dataset; known pathogenic alleles removed; naive rule at the predictor stage
"""

from __future__ import annotations

import numpy as np

from equip_rd.figures import panels_it4 as P4
from equip_rd.figures import panels_it5 as M
from equip_rd.figures import style
from equip_rd.figures import style_pub as S
from equip_rd.figures.style_pub import INK, PRED_AF, PRED_COLOR, PRED_FREE, PRED_LABEL, PRED_MARKER, PREDICTORS, RULE_COLOR

POP_LINE = {"standalone": "-", "augmenting": (0, (3, 1.6))}


def _groups(cfg, cfg4, controls=True):
    return P4._groups(cfg, cfg4, exploratory=False, controls=controls)


def _bold_note(fig, x, y):
    S.text(fig, x, y, "* 95% CI excludes no difference", fontsize=5.6, color=INK["muted"], va="baseline")


# ======================================================================================================================
# S1 — design
# ======================================================================================================================
def it5_supp1(t, cfg, cfg4):
    fig = S.figure(72)
    s = t["it5_catalogue_strata"]
    a = S.axes(fig, 26, 10, 44, 46)
    labels = [f"{i} {c}" for i, c in zip(s.inheritance, s.consequence)]
    y = np.arange(len(s))
    a.barh(y, s.n_selected, color=INK["secondary"], height=0.62, lw=0)
    for yi, n in zip(y, s.n_selected):
        a.text(n, yi, f"  {n}", va="center", fontsize=6, color=INK["primary"])
    a.set_yticks(y, labels); a.set_ylim(len(s) - 0.5, -0.5)
    a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False)
    a.set_xlim(0, s.n_selected.max() * 1.3); a.set_xlabel("Diseases")
    S.panel_letter(fig, 1.5, 6.5, "a"); S.panel_title(fig, 6, 6.5, "Inheritance and consequence")

    rr = t["it4_recall_by_rule"]
    rr = rr[(rr.tool == "Exomiser") & (rr.metric == "gene") & (rr.rule == "grpmax") & (rr.k == 1)]
    rr, _ = P4._pick(rr)
    n = rr.groupby("group").n_backgrounds.max()
    pops, absent, controls = list(cfg["populations_1kg"]), M._absent(cfg, cfg4, exploratory=False), list(cfg["same_callset_controls"])
    order = pops + absent + controls
    b = S.axes(fig, 96, 10, 80, 40)
    x = np.arange(len(order), dtype=float); x[len(pops):] += 0.8; x[len(pops) + len(absent):] += 0.8
    colors = [INK["primary"]] * len(pops) + [RULE_COLOR["faf95"]] * len(absent) + [INK["muted"]] * len(controls)
    for xi, g, c in zip(x, order, colors):
        b.bar(xi, n[g], width=0.7, color=c, lw=0)
    b.set_xticks(x, [M.NAMES.get(g, g) for g in order], rotation=90, ha="center")
    b.set_ylabel("Genomes")
    top = float(n[order].max())
    for text, lo, hi, c in (("in gnomAD", x[0], x[len(pops) - 1], INK["primary"]),
                            ("absent from gnomAD", x[len(pops)], x[len(pops) + len(absent) - 1], RULE_COLOR["faf95"]),
                            ("controls", x[len(pops) + len(absent)], x[-1], INK["muted"])):
        b.plot([lo - 0.35, hi + 0.35], [top * 1.12] * 2, color=c, lw=0.8)
        b.text((lo + hi) / 2, top * 1.16, text, ha="center", va="bottom", fontsize=6, color=c)
    b.set_ylim(0, top * 1.32)
    S.panel_letter(fig, 84, 6.5, "b"); S.panel_title(fig, 88.5, 6.5, f"{int(n[order].sum())} genomes from {len(order)} populations")
    return fig


# ======================================================================================================================
# S2 — reference size at three thresholds
# ======================================================================================================================
def it5_supp2(t, cfg, cfg4):
    fig = S.figure(72)
    b = t["it4_fig3_burden"]
    b = b[~b.is_full.astype(bool)]
    pops = list(cfg["populations_1kg"]); colors = style.population_colors(pops)
    for i, (th, x) in enumerate(zip(sorted(b.threshold.unique()), [14, 74, 134])):
        ax = S.axes(fig, x, 10, 42, 36)
        d = b[np.isclose(b.threshold, th)]
        grid = sorted(int(n) for n in d.n.unique()); pos = {n: j for j, n in enumerate(grid)}
        for ctx in ("standalone", "augmenting"):
            for p in pops:
                e = d[(d.population == p) & (d.context == ctx)].sort_values("n")
                if not e.empty:
                    ax.plot([pos[int(n)] for n in e.n], e.relative_burden, ls=POP_LINE[ctx], color=colors[p], lw=0.9,
                            marker="o" if ctx == "standalone" else None, ms=1.8, mec=INK["surface"], mew=0.2)
        ax.axhline(1, color=INK["rule"], lw=0.6, zorder=0)
        ax.set_yscale("log")
        ticks = [v for v in (1, 3, 10, 30, 100, 300) if v <= d.relative_burden.max() * 1.2]
        ax.set_yticks(ticks, [str(v) for v in ticks]); ax.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
        M._n_axis(ax, grid)
        ax.set_ylabel("Candidates, ratio to\nfull reference")
        S.panel_letter(fig, x - 12, 6.5, "abc"[i]); S.panel_title(fig, x - 7.5, 6.5, f"Threshold {100 * th:g}%")
    S.legend_block(fig, 14, 59, "Population", [(p, dict(ls="-", color=colors[p], lw=1.0)) for p in pops], ncol=3, col_width=14)
    S.legend_block(fig, 74, 59, "Reference", [("the group's genomes alone", dict(ls="-", color=INK["secondary"], lw=1.0, marker="o",
                                                                                  ms=2.0)),
                                              ("the group's genomes added to the other ancestry groups",
                                               dict(ls=POP_LINE["augmenting"], color=INK["secondary"], lw=1.0))])
    return fig


# ======================================================================================================================
# S3 — predictor stage in full
# ======================================================================================================================
def it5_supp3(t, cfg, cfg4):
    fig = S.figure(156)
    S.row_title(fig, 2, 6.0, "Reference built from the population's own ancestry group", "all five predictors")
    f = t["it4_fig3_predictor"]
    f = f[f.domain == "within_domain"].copy()
    full = f.groupby("population").n.max()
    f = f[f.n != f.population.map(full)]
    grid = sorted(int(n) for n in f.n.unique())
    a = S.axes(fig, 16, 16, 44, 32)
    for p, dg in zip(PREDICTORS, S.offsets(5, 0.4)):
        d = f[f.predictor == p]
        M._median_range(a, list(range(len(grid))), [list(d[d.n == n].relative_burden) for n in grid], PRED_COLOR[p],
                        marker=PRED_MARKER[p], dodge=dg)
    a.axhline(1, color=INK["rule"], lw=0.6, zorder=0)
    a.set_yscale("log"); a.set_yticks([1, 3, 10], ["1", "3", "10"]); a.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
    M._n_axis(a, grid); a.set_ylabel("Candidates after cutoff,\nratio to full reference")
    S.panel_letter(fig, 2, 13, "a"); S.panel_title(fig, 6.5, 13, "Candidates after cutoff")

    z, gridr = M._refsize(t)
    b = S.axes(fig, 76, 16, 44, 32)
    for p, dg in zip(PREDICTORS, S.offsets(5, 0.4)):
        d = z[z.tool == f"predictor:{p}"]
        M._median_range(b, list(range(len(gridr))), [list(d[d.x == n].recall) for n in gridr], PRED_COLOR[p], marker=PRED_MARKER[p],
                        dodge=dg)
    M._n_axis(b, gridr, full=-1); b.set_ylabel("Recall at rank 1")
    S.panel_letter(fig, 63, 13, "b"); S.panel_title(fig, 67.5, 13, "Ranking by score alone")

    # c: BayesDel + AF in the 1000 Genomes genomes, as published and with each genome's own alleles removed
    r = t["it5_predictor_recall"]
    r = r[(r.cohort == "1KG") & (r.condition == "gnomad") & (r.k == 1) & (r.predictor == "BayesDel_addAF")]
    pops = list(cfg["populations_1kg"])
    c = S.axes(fig, 146, 16, 31, 32)
    S.rows(c, pops)
    for y, p in enumerate(pops):
        xs = [r[(r.group == p) & (r.score == sc)].iloc[0] for sc in ("observed", "emulated_own_genome_removed")]
        S.hbars(c, [y - 0.15, y + 0.15], [x.recall for x in xs], [x.ci_low for x in xs], [x.ci_high for x in xs], base=0.0, height=0.26,
                colors=[INK["surface"], PRED_COLOR["BayesDel_addAF"]], edges=[PRED_COLOR["BayesDel_addAF"], None])
    c.set_xlim(0, 1.0); c.set_xlabel("Recall at rank 1")
    S.panel_letter(fig, 129, 13, "c"); S.panel_title(fig, 133.5, 13, "BayesDel + AF")
    S.legend_block(fig, 129, 61, None, [("as published", dict(band=INK["surface"], edge=PRED_COLOR["BayesDel_addAF"])),
                                        ("own alleles removed", dict(band=PRED_COLOR["BayesDel_addAF"]))])
    S.legend_block(fig, 16, 61, None, [(PRED_LABEL[p], dict(marker=PRED_MARKER[p], color=PRED_COLOR[p], ms=3.0, ls="-", lw=1.0))
                                       for p in PREDICTORS], ncol=5, col_width=22)

    # row 2: grids for the groups absent from gnomAD and, for rank 5, the 1000 Genomes populations
    S.row_title(fig, 2, 78.0, "Groups without reference data and populations in the reference database", "same reading as Fig. 2")
    groups = M._absent(cfg, cfg4, exploratory=False)
    labels = M._row_labels(groups, M._hgdp_n(t))
    s = t["it5_stage_ratio"]; s = s[(s.cohort == "HGDP") & (s.condition == "gnomad") & (s.score == "observed")
                                    & (s.domain == "out_of_domain_retained")]
    d = M._grid_axes(fig, 30, 90, 26, 5, gap=True)
    vals = [[float(s[(s.group == g) & (s.predictor == p)].iloc[0].ratio) for p in PREDICTORS] for g in groups]
    res = [[bool((lambda r: r.ci_low > 1 or r.ci_high < 1)(s[(s.group == g) & (s.predictor == p)].iloc[0])) for p in PREDICTORS]
           for g in groups]
    xs, _ = S.heatmap(d, vals, rows=labels, cols=PREDICTORS, col_labels=[PRED_LABEL[p] for p in PREDICTORS], fmt=M._fold, vmin=-2,
                      vmax=2, transform=np.log2, resolved=res, col_gaps=[3])
    d.set_ylim(len(groups) - 0.5, -0.95); M._family_heads(d, xs, PREDICTORS)
    S.panel_letter(fig, 2, 86, "d"); S.panel_title(fig, 6.5, 86, "Out-of-scope candidates kept")

    e = M._grid_axes(fig, 84, 90, 26, 5, gap=True)
    M.predictor_recall_grid(e, t, "HGDP", groups, PREDICTORS, labels, False, k=5)
    S.panel_letter(fig, 78, 86, "e"); S.panel_title(fig, 82.5, 86, "Rank 5, no reference data")
    pops5 = [p for p in pops if p != cfg["ratio_reference_population"]]
    g5 = M._grid_axes(fig, 140, 90, 26, 3)
    M.predictor_recall_grid(g5, t, "1KG", pops5, PRED_FREE, pops5, True, k=5)
    S.panel_letter(fig, 126, 86, "f"); S.panel_title(fig, 130.5, 86, "Rank 5, in the database")

    S.colour_key(fig, 30, 136, 30, vmin=-2, vmax=2, ticks=[-2, 0, 2], labels=["×0.25", "×1", "×4"],
                 title="Ratio to controls (d)", left_word="fewer candidates", right_word="more")
    S.colour_key(fig, 84, 136, 30, vmin=-0.2, vmax=0.2, ticks=[-0.2, 0, 0.2], labels=[M.MINUS + "0.2", "0", "+0.2"],
                 title="Recall difference (e, f)", left_word="lower in group", right_word="higher", reverse=True)
    _bold_note(fig, 126, 139)
    return fig


# ======================================================================================================================
# S4 — prioritisation tools by frequency rule, ranks 1 and 5
# ======================================================================================================================
COLS4 = [("Exomiser", "global"), ("Exomiser", "grpmax"), ("Exomiser", "faf95"), ("LIRICAL", "grpmax"), ("DeepRare", "grpmax")]
COL4_LABEL = ["Exomiser, global AF", "Exomiser, grpmax", "Exomiser, FAF", "LIRICAL, grpmax", "DeepRare, grpmax"]


def it5_supp4(t, cfg, cfg4):
    fig = S.figure(112)
    r = t["it5_recall_by_rule"]
    r = r[r.analysis_set == "union"]
    pops = list(cfg["populations_1kg"])
    hg = _groups(cfg, cfg4)
    rows = [("1KG", p) for p in pops] + [("HGDP", g) for g in hg]
    labels = pops + [M.NAMES[g] for g in hg]
    for ki, (k, x0) in enumerate(((1, 30), (5, 112))):
        ax = M._grid_axes(fig, x0, 14, 64, 5, cell=8.6)
        vals = []
        for cohort, g in rows:
            row = []
            for tool, rule in COLS4:
                x = r[(r.cohort == cohort) & (r.group == g) & (r.tool == tool) & (r.metric == M.TOOL_METRIC[tool]) & (r.rule == rule)
                      & (r.k == k)]
                row.append(float(x.iloc[0].recall) if not x.empty else np.nan)
            vals.append(row)
        S.heatmap(ax, vals, rows=labels, cols=COL4_LABEL, fmt=lambda v: f"{v:.2f}", vmin=0.6, vmax=1.0, row_gaps=[len(pops)],
                  show_rows=ki == 0, cmap=S.sequential_cmap())
        S.panel_letter(fig, x0 - (26 if ki == 0 else 4.5), 10.5, "ab"[ki]); S.panel_title(fig, x0, 10.5, f"Recall at rank {k}")
    S.colour_key(fig, 30, 98, 34, vmin=0.6, vmax=1.0, ticks=[0.6, 0.8, 1.0], labels=["0.6", "0.8", "1.0"], title="Recall",
                 left_word="lower", right_word="higher", cmap=S.sequential_cmap())
    S.text(fig, 76, 101, "Rows above the gap: populations in the reference database; below: groups absent\n"
                         "from it and their controls. DeepRare: correct disease.",
           fontsize=5.8, color=INK["muted"], va="top")
    return fig


# ======================================================================================================================
# S5 — local panel in detail
# ======================================================================================================================
FILL = {"faf95": RULE_COLOR["faf95"], "point_af": RULE_COLOR["point_af"]}


def it5_supp5(t, cfg, cfg4):
    fig = S.figure(160)
    rb = t["it4_rescue_burden"]
    groups = _groups(cfg, cfg4)
    absent = M._absent(cfg, cfg4, exploratory=False)

    # a: equal panel size (nine individuals): extra drop in candidates beyond the controls' drop
    a = S.axes(fig, 18, 12, 36, 30)
    S.rows(a, [M.NAMES[g] for g in absent])
    vals = []
    for y, g in enumerate(absent):
        xs = [rb[(rb.group == g) & (rb.panel == "matched") & (rb.local_rule == r)].iloc[0] for r in ("faf95", "point_af")]
        S.hbars(a, [y - 0.15, y + 0.15], [x.drop_did for x in xs], [x.did_ci_low for x in xs], [x.did_ci_high for x in xs], base=0.0,
                height=0.26, colors=[FILL["faf95"], FILL["point_af"]])
        vals += [x.did_ci_low for x in xs] + [x.did_ci_high for x in xs]
    S.ref_line(a, 0, color=INK["secondary"])
    a.set_xlim(*M._pad(min(vals + [0]), max(vals), 0.08))
    a.set_xlabel("Extra drop in candidates,\npercentage points")
    S.panel_letter(fig, 2, 8.5, "a"); S.panel_title(fig, 6.5, 8.5, "Equal panel size")

    # b: unrelated members (filled) against all members (outlined)
    b = S.axes(fig, 79, 12, 36, 40)
    S.rows(b, [M.NAMES[g] for g in groups])
    b.axhline(len(absent) - 0.5, color=INK["secondary"], lw=0.5)
    vv = []
    for y, g in enumerate(groups):
        ys, v, cols, edges = [], [], [], []
        for k, (r, panel) in enumerate((("faf95", "pruned"), ("faf95", "unpruned"), ("point_af", "pruned"), ("point_af", "unpruned"))):
            x = rb[(rb.group == g) & (rb.panel == panel) & (rb.local_rule == r)]
            if x.empty:
                continue
            ys.append(y + S.offsets(4, 0.66)[k]); v.append(float(x.iloc[0].pct_surviving))
            cols.append(FILL[r] if panel == "pruned" else INK["surface"]); edges.append(None if panel == "pruned" else FILL[r])
        S.hbars(b, ys, v, base=0.0, height=0.15, colors=cols, edges=edges)
        vv += v
    b.set_xlim(0, max(vv) * 1.1); b.set_xlabel("Variants remaining (%)")
    S.panel_letter(fig, 63, 8.5, "b"); S.panel_title(fig, 67.5, 8.5, "Unrelated against all members")

    # c: controls, panel of nine from their own dataset against nine from another dataset
    ctl = list(cfg["same_callset_controls"])
    c = S.axes(fig, 140, 12, 37, 22)
    S.rows(c, [M.NAMES[g] for g in ctl])
    vv = []
    for y, g in enumerate(ctl):
        ys, v, cols, edges = [], [], [], []
        for k, (r, panel) in enumerate((("faf95", "matched"), ("faf95", "cross_callset"), ("point_af", "matched"),
                                        ("point_af", "cross_callset"))):
            x = rb[(rb.group == g) & (rb.panel == panel) & (rb.local_rule == r)]
            if x.empty:
                continue
            ys.append(y + S.offsets(4, 0.66)[k]); v.append(float(x.iloc[0].pct_surviving))
            cols.append(FILL[r] if panel == "matched" else INK["surface"]); edges.append(None if panel == "matched" else FILL[r])
        S.hbars(c, ys, v, base=0.0, height=0.15, colors=cols, edges=edges)
        vv += v
    c.set_xlim(0, max(vv) * 1.15); c.set_xlabel("Variants remaining (%)")
    S.panel_letter(fig, 124, 8.5, "c"); S.panel_title(fig, 128.5, 8.5, "Controls: another dataset")

    # d: share of carried known pathogenic alleles removed by the panel alone
    hc = t["it4_rescue_harm_clinvar"]
    e = S.axes(fig, 140, 46, 37, 30)
    hgs = [g for g in groups if g in set(hc.group)]
    S.rows(e, [M.NAMES[g] for g in hgs])
    for y, g in enumerate(hgs):
        xs = [hc[(hc.group == g) & (hc.local_rule == r)] for r in ("faf95", "point_af")]
        v = [100 * float(x.iloc[0].share_removed) if not x.empty and np.isfinite(x.iloc[0].share_removed) else np.nan for x in xs]
        S.hbars(e, [y - 0.15, y + 0.15], v, base=0.0, height=0.26, colors=[FILL["faf95"], FILL["point_af"]])
        if all(not np.isfinite(x) for x in v):
            e.text(2, y, "none carried", fontsize=5.4, color=INK["muted"], va="center")
    e.set_xlim(0, 100); e.set_xlabel("Carried pathogenic alleles\nremoved by the panel (%)")
    S.panel_letter(fig, 124, 42.5, "d"); S.panel_title(fig, 128.5, 42.5, "Known pathogenic alleles")

    S.legend_block(fig, 18, 58, "Local panel rule", [("FAF", dict(band=FILL["faf95"])), ("naive", dict(band=FILL["point_af"]))])
    S.legend_block(fig, 79, 62, "Bars in b and c", [("unrelated members (b); own dataset (c)", dict(band=INK["secondary"])),
                                                    ("all members (b); another dataset (c)",
                                                     dict(band=INK["surface"], edge=INK["secondary"]))])

    # row 2: naive rule at the predictor stage (as Fig. 3f, g)
    S.row_title(fig, 2, 92.0, "Naive rule at the predictor stage", "groups absent from the reference database, compared with controls")
    grp = M._absent(cfg, cfg4, exploratory=False)
    f = M._grid_axes(fig, 40, 104, 34, 5, gap=True)
    ys = M._p_local_ratio(f, t, grp, panel="point_af")
    g = M._grid_axes(fig, 82, 104, 34, 5, gap=True)
    M._p_local_recall(g, t, grp, panel="point_af")
    for tick in list(f.get_yticklabels()):
        if tick.get_text() == "+ panel":
            tick.set_text("+ naive panel")
    S.panel_letter(fig, 2, 100.5, "e"); S.panel_title(fig, 6.5, 100.5, "Candidates after cutoff")
    S.panel_letter(fig, 78, 100.5, "f"); S.panel_title(fig, 82.5, 100.5, "Ranking by score alone")
    S.colour_key(fig, 130, 104, 30, vmin=-2, vmax=2, ticks=[-2, 0, 2], labels=["×0.25", "×1", "×4"],
                 title="Ratio to controls (e)", left_word="fewer", right_word="more")
    S.colour_key(fig, 130, 122, 30, vmin=-0.2, vmax=0.2, ticks=[-0.2, 0, 0.2], labels=[M.MINUS + "0.2", "0", "+0.2"],
                 title="Recall difference (f)", left_word="lower", right_word="higher", reverse=True)
    _bold_note(fig, 130, 140)
    return fig


FIGURES_IT5_SUPP = {
    "it5_supp1": (it5_supp1, ["it5_catalogue_strata", "it4_recall_by_rule"]),
    "it5_supp2": (it5_supp2, ["it4_fig3_burden"]),
    "it5_supp3": (it5_supp3, ["it4_fig3_predictor", "it5_refsize_recall", "it5_predictor_recall", "it5_stage_ratio"]),
    "it5_supp4": (it5_supp4, ["it5_recall_by_rule"]),
    "it5_supp5": (it5_supp5, ["it4_rescue_burden", "it4_rescue_harm_clinvar", "it5_stage_ratio", "it5_predictor_recall"]),
}
