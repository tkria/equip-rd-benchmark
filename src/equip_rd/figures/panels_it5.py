"""Iteration-5 main figures in the publication style (style_pub). Drawing only: every panel reads contract-validated tables;
no result number is typed here. Reader-facing wording only: no internal labels.

  it5_fig1  a benchmark schematic   b diseases by organ system (selected against eligible)
  it5_fig2  columns = pipeline steps (frequency filter | variant effect predictors: cutoff, score alone | gene prioritisation)
            row 1 populations in gnomAD (relative to CEU): a b c d    row 2 groups absent from gnomAD (relative to controls): e f g h
  it5_fig3  same columns; row 1 own-population reference size: a b c d   row 2 local panel for absent groups: e f g h
            row 3 i risk of removing a causal variant (how each rule decides; probability that the panel removes a causal variant)
"""

from __future__ import annotations

import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

from equip_rd.figures import panels_it4 as P4
from equip_rd.figures import style_pub as S
from equip_rd.figures.style_pub import INK, PRED_AF, PRED_COLOR, PRED_FREE, PRED_LABEL, PRED_MARKER, PREDICTORS, RULE_COLOR, RULE_LABEL

TOOLS = ["Exomiser", "LIRICAL", "DeepRare"]
TOOL_MARKER = {"Exomiser": "o", "LIRICAL": "s", "DeepRare": "D"}
TOOL_METRIC = {"Exomiser": "gene", "LIRICAL": "gene", "DeepRare": "disease_strict"}
FREQ_RULES = ["global", "grpmax", "faf95"]
FREQ_RULE_LABEL = {"global": "global AF", "grpmax": "grpmax", "faf95": "FAF (95%)"}
FREQ_RULE_KEY = {"global": dict(marker="o", filled=False, color=INK["primary"]),
                 "grpmax": dict(marker="o", filled=True, color=INK["primary"]),
                 "faf95": dict(marker="X", filled=True, color=INK["muted"])}
LOCAL = {"gnomad": "gnomad", "faf95": "rescue_faf95_pruned", "point_af": "rescue_point_af_pruned"}
MARGIN = 0.10
NAMES = {"OCE": "Oceanian", "BIA": "Biaka", "MBU": "Mbuti", "AMZ": "Amazonian", "HYRI": "Yoruba", "HAN": "Han",
         "FRA": "French"}


def _absent(cfg, cfg4, exploratory=True):
    return P4._groups(cfg, cfg4, exploratory=exploratory, controls=False)


def _is_exploratory(cfg4, g):
    return g in cfg4["out_of_reference_groups_added"]


def _hgdp_n(t):
    s = t["it5_stage_ratio"]
    s = s[(s.cohort == "HGDP") & (s.condition == "gnomad") & (s.predictor == "none")]
    return dict(zip(s.group, s.n_backgrounds.astype(int)))


def _row_labels(groups, n=None):
    return [f"{NAMES.get(g, g)} ({n[g]})" if n and g in n else NAMES.get(g, g) for g in groups]


def _row_colors(cfg4, groups):
    return [INK["muted"] if _is_exploratory(cfg4, g) else INK["primary"] for g in groups]


def _pad(lo, hi, frac=0.08):
    span = hi - lo
    return lo - frac * span, hi + frac * span


def _log_limits(values, lo_floor=None):
    v = np.asarray([x for x in values if np.isfinite(x) and x > 0])
    lo, hi = np.log(v.min()), np.log(v.max())
    lo, hi = _pad(lo, hi, 0.07)
    return float(np.exp(lo)), float(np.exp(hi))


# ======================================================================================================================
# Fig. 1 — the benchmark
# ======================================================================================================================
def _card(ov, x, y, w, h, kind, lw=0.0, ls="-"):
    fill, ink = S.STAGE[kind]
    ov.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.6", facecolor=fill,
                                edgecolor=ink if lw else "none", lw=lw, ls=ls, zorder=1))
    return ink


def _arrow(ov, x0, y0, x1, y1, color=INK["muted"], ls="-", lw=0.9):
    ov.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6.5, color=color, lw=lw, ls=ls,
                                 shrinkA=0, shrinkB=0, zorder=3))


def _icon_dna(ov, x, y, w=9, h=5, color=INK["secondary"]):
    xs = np.linspace(0, w, 60)
    for phase in (0, np.pi):
        ov.plot(x + xs, y + h / 2 + (h / 2.4) * np.sin(xs / w * 2 * np.pi * 1.5 + phase), color=color, lw=0.8, zorder=3)
    for xi in np.linspace(0.6, w - 0.6, 7):
        a = (h / 2.4) * np.sin(xi / w * 2 * np.pi * 1.5)
        ov.plot([x + xi] * 2, [y + h / 2 - a, y + h / 2 + a], color=color, lw=0.4, zorder=2)
    ov.add_patch(Circle((x + w * 0.62, y + h / 2), 0.75, facecolor="#C0392B", lw=0, zorder=4))


def _icon_people(ov, x, y, colors, s=1.0):
    for i, c in enumerate(colors):
        cx = x + i * 3.4 * s
        ov.add_patch(Circle((cx + 1.2 * s, y + 1.0 * s), 0.95 * s, facecolor=c, lw=0, zorder=3))
        ov.add_patch(FancyBboxPatch((cx, y + 2.3 * s), 2.4 * s, 2.6 * s, boxstyle=f"round,pad=0,rounding_size={1.0 * s}",
                                    facecolor=c, lw=0, zorder=3))


def _icon_genome(ov, x, y, w=16):
    ov.add_patch(FancyBboxPatch((x, y), w, 2.2, boxstyle="round,pad=0,rounding_size=1.1", facecolor="#d9d9d4", lw=0, zorder=3))
    for xi in (0.18, 0.31, 0.47, 0.58, 0.74, 0.86):
        ov.plot([x + w * xi] * 2, [y + 0.3, y + 1.9], color=INK["muted"], lw=0.5, zorder=4)
    ov.plot([x + w * 0.66] * 2, [y - 0.8, y + 3.0], color="#C0392B", lw=1.3, zorder=5)


def _icon_funnel(ov, cx, y, color):
    ov.add_patch(Polygon([(cx - 5, y), (cx + 5, y), (cx + 1.2, y + 4.2), (cx + 1.2, y + 7), (cx - 1.2, y + 7.8), (cx - 1.2, y + 4.2)],
                         closed=True, facecolor=color, alpha=0.85, lw=0, zorder=3))
    for dx in (-3.4, -1.2, 1.0, 3.2):
        ov.add_patch(Circle((cx + dx, y - 1.3), 0.55, facecolor=INK["muted"], lw=0, zorder=3))
    ov.add_patch(Circle((cx, y + 9.2), 0.55, facecolor="#C0392B", lw=0, zorder=3))


def _icon_scores(ov, cx, y, color):
    hs = [3.0, 6.8, 2.2, 8.4, 4.4]
    for i, hh in enumerate(hs):
        ov.add_patch(Rectangle((cx - 5.5 + i * 2.3, y + 9 - hh), 1.6, hh, facecolor=color if hh > 5 else "#cfd8cf", lw=0, zorder=3))
    ov.plot([cx - 6.2, cx + 6.0], [y + 4.2, y + 4.2], color=INK["secondary"], lw=0.6, ls=(0, (2, 1.2)), zorder=4)


def _icon_ranked(ov, cx, y, color):
    for i, ww in enumerate((9, 7, 6, 4.5)):
        c = color if i == 0 else "#ddd6c4"
        ov.add_patch(FancyBboxPatch((cx - 4, y + i * 2.4), ww, 1.6, boxstyle="round,pad=0,rounding_size=0.6", facecolor=c, lw=0,
                                    zorder=3))
        ov.text(cx - 5.2, y + i * 2.4 + 0.85, str(i + 1), fontsize=5.2, ha="right", va="center", color=INK["secondary"], zorder=3)


def _lines(ov, x, y, lines, dy=2.7, **kw):
    kw.setdefault("fontsize", 6)
    kw.setdefault("color", INK["secondary"])
    for i, ln in enumerate(lines):
        if isinstance(ln, tuple):
            ln, extra = ln
            ov.text(x, y + i * dy, ln, va="top", ha="left", **{**kw, **extra}, zorder=4)
        else:
            ov.text(x, y + i * dy, ln, va="top", ha="left", **kw, zorder=4)


def _genome_counts(t, cfg, cfg4):
    rr = t["it4_recall_by_rule"]
    rr = rr[(rr.tool == "Exomiser") & (rr.metric == "gene") & (rr.rule == "grpmax") & (rr.k == 1)]
    rr, _ = P4._pick(rr)
    n = rr.groupby("group").n_backgrounds.max()
    pops, absent, controls = list(cfg["populations_1kg"]), _absent(cfg, cfg4, exploratory=False), list(cfg["same_callset_controls"])
    return {"in": (int(n[pops].sum()), len(pops)), "absent": (int(n[absent].sum()), len(absent)),
            "controls": (int(n[controls].sum()), len(controls))}


def _schematic(fig, t, cfg, cfg4, y0):
    ov = S.overlay(fig)
    b = t["it5_catalogue_branches"]
    n_dis = int(b.n_selected.sum())
    gc = _genome_counts(t, cfg, cfg4)
    n_gen = sum(v[0] for v in gc.values()); n_pop = sum(v[1] for v in gc.values())
    oor, ctl = "#882255", INK["muted"]

    # inputs
    _card(ov, 2, y0 + 2, 40, 22, "input")
    _icon_dna(ov, 4.5, y0 + 4.5)
    ov.text(16, y0 + 5.0, f"{n_dis} diseases", fontsize=7, fontweight="bold", va="top", color=INK["primary"], zorder=4)
    _lines(ov, 4.5, y0 + 11.5, ["one known pathogenic coding variant", "and the phenotype terms of the", "disease, per case"])
    _card(ov, 2, y0 + 27, 40, 27, "input")
    _icon_people(ov, 4.5, y0 + 29.3, [INK["primary"], oor, ctl], s=0.95)
    ov.text(16, y0 + 30.0, f"{n_gen} genomes", fontsize=7, fontweight="bold", va="top", color=INK["primary"], zorder=4)
    ov.text(16, y0 + 33.4, f"from {n_pop} populations", fontsize=6, va="top", color=INK["secondary"], zorder=4)
    for i, (key, label, c) in enumerate((("in", "in the reference database", INK["primary"]), ("absent", "absent from the database", oor),
                                         ("controls", "controls, same dataset", ctl))):
        yy = y0 + 39.2 + i * 4.2
        ov.add_patch(Circle((5.6, yy + 1.1), 0.9, facecolor=c, lw=0, zorder=4))
        ov.text(8.0, yy, f"{gc[key][0]}", fontsize=6, fontweight="bold", va="top", color=INK["primary"], zorder=4)
        ov.text(13.4, yy, label, fontsize=6, va="top", color=INK["secondary"], zorder=4)

    # simulated patient
    _card(ov, 48, y0 + 15, 22, 26, "input")
    ov.text(50, y0 + 17.5, "Simulated patient", fontsize=6.4, fontweight="bold", va="top", color=INK["primary"], zorder=4)
    _icon_genome(ov, 51, y0 + 24)
    _lines(ov, 50, y0 + 29.5, ["variant placed in a", "real genome at the", "genotype that its", "inheritance needs"], dy=2.5,
           fontsize=5.8)
    _arrow(ov, 42.5, y0 + 13, 47.6, y0 + 22)
    _arrow(ov, 42.5, y0 + 40.5, 47.6, y0 + 34)

    # stages
    stages = [
        (75, "frequency", "1", ["Frequency", "filter"], _icon_funnel,
         ["removes variants that are", "common in the reference", "database"], "candidates left"),
        (110.5, "predictor", "2", ["Variant effect", "predictors"], _icon_scores,
         [("frequency-free:", dict(color=INK["primary"])), "BayesDel, REVEL,", "AlphaMissense",
          ("use allele frequency:", dict(color=INK["primary"])), "BayesDel + AF, ClinPred"], "candidates after cutoff;\nrank by score"),
        (146, "prioritisation", "3", ["Gene", "prioritisation"], _icon_ranked,
         ["Exomiser, LIRICAL and", "DeepRare rank genes using", "the patient's phenotype"], "causal gene ranked first"),
    ]
    w, top, h = 32, y0 + 2, 50
    for x, kind, num, title, icon, body, measured in stages:
        ink = _card(ov, x, top, w, h, kind)
        ov.add_patch(Circle((x + 4, top + 4.6), 2.0, facecolor=ink, lw=0, zorder=4))
        ov.text(x + 4, top + 4.6, num, fontsize=6.5, fontweight="bold", color="white", ha="center", va="center_baseline", zorder=5)
        ov.text(x + 7.4, top + 2.4, "\n".join(title), fontsize=7, fontweight="bold", color=ink, va="top", linespacing=1.05,
                zorder=4)
        icon(ov, x + w / 2, top + 11.0, ink)
        _lines(ov, x + 2.2, top + 22.5, body, dy=2.55, fontsize=5.8)
        ov.text(x + 2.2, top + h - 12.6, "measured", fontsize=5.6, fontweight="bold", color=ink, va="top", zorder=4)
        ov.text(x + 2.2, top + h - 10.1, measured, fontsize=5.8, color=INK["primary"], va="top", linespacing=1.1, zorder=4)
        ov.text(x + w - 1.6, top + h - 1.4, "+ new method", fontsize=5.2, color=ink, style="italic", ha="right", va="bottom",
                zorder=4)
    _arrow(ov, 70.5, y0 + 28, 74.6, y0 + 28)
    _arrow(ov, 107.2, y0 + 25, 110.3, y0 + 25, color=S.STAGE["frequency"][1])
    # the prioritisation tools receive the filtered candidates directly; predictor cutoffs are measured on the same candidates
    ink1 = S.STAGE["frequency"][1]
    ov.plot([96, 96, 160, 160], [y0 + 52.2, y0 + 54.0, y0 + 54.0, y0 + 53.6], color=ink1, lw=0.9, solid_capstyle="butt",
            solid_joinstyle="miter", zorder=3)
    _arrow(ov, 160, y0 + 53.7, 160, y0 + 52.3, color=ink1)

    # what the benchmark varies (all of it acts on the frequency reference)
    _card(ov, 75, y0 + 56.5, 103, 16, "varied")
    vink = S.STAGE["varied"][1]
    ov.text(77, y0 + 58.2, "What the benchmark varies, at the frequency filter", fontsize=6.2, fontweight="bold", color=vink,
            va="top", zorder=4)
    chips = [("Frequency rule", "global AF, grpmax\nor FAF"),
             ("Reference size", "none to all genomes of the\nmatching ancestry group"),
             ("Local panel", "genomes of the patient's own\ngroup, naive or FAF rule")]
    for i, (head, body) in enumerate(chips):
        xx = 77 + i * 34
        ov.text(xx, y0 + 62.3, head, fontsize=5.9, fontweight="bold", color=INK["primary"], va="top", zorder=4)
        ov.text(xx, y0 + 65.2, body, fontsize=5.5, color=INK["secondary"], va="top", linespacing=1.15, zorder=4)
    _arrow(ov, 85, y0 + 56.4, 85, y0 + 52.3, color=vink, ls=(0, (2, 1.2)))


def _p_branches(fig, t, x, y, w, h):
    b = t["it5_catalogue_branches"].sort_values("n_eligible", ascending=False)
    ax = S.axes(fig, x, y, w, h)
    yy = np.arange(len(b))
    ax.barh(yy, b.n_eligible, color="#e3e3de", height=0.72, lw=0, zorder=2)
    ax.barh(yy, b.n_selected, color=INK["secondary"], height=0.72, lw=0, zorder=3)
    ax.set_yticks(yy, [s[0].upper() + s[1:] for s in b.hpo_branch_label])
    ax.set_ylim(len(b) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, b.n_eligible.max() * 1.04)
    ax.set_xlabel("Diseases")
    ax.xaxis.grid(True, color=INK["zebra"], lw=0.6); ax.set_axisbelow(True)
    ov = S.overlay(fig)
    kx, ky = x + w - 34, y + h - 13
    for i, (lab, c) in enumerate((("selected", INK["secondary"]), ("eligible, not selected", "#e3e3de"))):
        ov.add_patch(Rectangle((kx, ky + i * 3.3), 4, 2, facecolor=c, lw=0, zorder=4))
        ov.text(kx + 5.5, ky + i * 3.3 + 1.0, lab, fontsize=6, va="center", color=INK["primary"], zorder=4)
    return ax, int(b.n_selected.sum()), int((b.n_selected > 0).sum())


def it5_fig1(t, cfg, cfg4):
    fig = S.figure(142)
    S.panel_letter(fig, 1.5, 4.0, "a")
    _schematic(fig, t, cfg, cfg4, y0=4)
    ax, n_dis, n_sys = _p_branches(fig, t, 44, 88.5, 132, 44)
    S.panel_letter(fig, 1.5, 85.5, "b")
    S.panel_title(fig, 6, 85.5, f"{n_dis} diseases across {n_sys} organ systems")
    return fig


# ======================================================================================================================
# Fig. 2 — disparity at each step
# ======================================================================================================================
COLS = [17.0, 59.0, 101.0, 143.0]
COL_W = 35.5


def _headers(fig, y=1.5, last="Gene prioritisation"):
    S.step_header(fig, COLS[0] - 2, COLS[0] + COL_W, y, 1, "Frequency filter", "frequency")
    S.step_header(fig, COLS[1] - 2, COLS[2] + COL_W, y, 2, "Variant effect predictors", "predictor")
    S.step_header(fig, COLS[3] - 2, COLS[3] + COL_W, y, 3, last, "prioritisation")


def _label_panel(fig, x, y_axes_top, letter, title=None):
    S.panel_letter(fig, x - 4.5, y_axes_top - 2.6, letter)
    if title:
        S.panel_title(fig, x, y_axes_top - 2.6, title)


def _groups_1kg(cfg):
    return [p for p in cfg["populations_1kg"] if p != cfg["ratio_reference_population"]]


RULE_FILL = {"global": "#cfcfca", "grpmax": "#3a3a3a", "faf95": "#8f8f8a"}
TOOL_FILL = {"Exomiser": "#2b2b2b", "LIRICAL": "#8f8f8a", "DeepRare": "#d2d2cd"}
TOOL_EDGE = {"Exomiser": None, "LIRICAL": None, "DeepRare": "#4d4d4d"}
MINUS = "−"


def _signed(v, digits=2):
    if round(v, digits) == 0:
        return f"{0:.{digits}f}"
    s = f"{v:+.{digits}f}"
    return s.replace("-", MINUS)


def _fold(v):
    return f"×{v:.2f}"


def _p_filter_1kg(ax, t, cfg):
    """Candidates after each frequency rule, ratio to CEU: bars from parity (1) on a log axis, 95% whiskers."""
    pops = _groups_1kg(cfg)
    d = t["fig2_disparity"]; d = d[d.stage == "frequency"]
    S.rows(ax, pops)
    vals = []
    for y, p in enumerate(pops):
        rr = [d[(d.population == p) & (d.rule == r)].iloc[0] for r in FREQ_RULES]
        S.hbars(ax, [y + o for o in S.offsets(3, 0.56)], [r.ratio_vs_ref for r in rr], [r.ci_low for r in rr],
                [r.ci_high for r in rr], base=1.0, height=0.2, colors=[RULE_FILL[r] for r in FREQ_RULES])
        vals += [r.ci_high for r in rr] + [r.ratio_vs_ref for r in rr]
    S.ref_line(ax, 1, color=INK["secondary"])
    lo, hi = _log_limits(vals + [0.85, 1.15])
    S.log_ratio_axis(ax, min(lo, 0.8), hi)


def _p_filter_absent(ax, t, cfg, cfg4, labels):
    groups = _absent(cfg, cfg4, exploratory=False)
    s = t["it5_stage_ratio"]
    s = s[(s.cohort == "HGDP") & (s.condition == "gnomad") & (s.predictor == "none")]
    S.rows(ax, labels)
    rr = [s[s.group == g].iloc[0] for g in groups]
    S.hbars(ax, list(range(len(groups))), [r.ratio for r in rr], [r.ci_low for r in rr], [r.ci_high for r in rr], base=1.0,
            height=0.42, colors=[RULE_FILL["grpmax"]] * len(groups))
    S.ref_line(ax, 1, color=INK["secondary"])
    lo, hi = _log_limits([r.ci_low for r in rr] + [r.ci_high for r in rr] + [1.0])
    S.log_ratio_axis(ax, min(lo, 0.4), hi)


def _grid_axes(fig, x, y, h, ncols, gap=False, cell=6.4):
    w = cell * ncols + (0.35 * cell if gap else 0.0)
    return S.axes(fig, x, y, w, h)


def _family_heads(ax, xs, preds):
    free = [x for x, p in zip(xs, preds) if p in PRED_FREE]
    af = [x for x, p in zip(xs, preds) if p in PRED_AF]
    for xx, word in ((free, "frequency-free"), (af, "uses allele frequency")):
        if xx:
            ax.text((min(xx) + max(xx) + 1) / 2, -0.8, word, ha="center", va="center", fontsize=5.4, color=INK["muted"])


def predictor_change_grid(ax, t, cohort, groups, preds, labels, show_labels, condition="gnomad"):
    """Fold change in the candidate ratio across each predictor's cutoff, on the same (matched) variants: x0.67 means the
    excess over the reference shrinks by a third, x1.5 that it grows by half. Asterisk: the 95% interval excludes no change."""
    s = t["it5_stage_ratio"]
    s = s[(s.cohort == cohort) & (s.condition == condition) & (s.domain == "within_domain") & (s.score == "observed")]
    vals, res = [], []
    for g in groups:
        row_v, row_r = [], []
        for p in preds:
            r = s[(s.group == g) & (s.predictor == p)]
            if r.empty or not np.isfinite(r.iloc[0].log2_change):
                row_v.append(np.nan); row_r.append(False); continue
            r = r.iloc[0]
            row_v.append(2 ** r.log2_change)
            row_r.append(bool(r.change_ci_low > 0 or r.change_ci_high < 0))
        vals.append(row_v); res.append(row_r)
    gap = [j for j, p in enumerate(preds) if p in PRED_AF][:1]
    xs, _ = S.heatmap(ax, vals, rows=labels, cols=preds, col_labels=[PRED_LABEL[p] for p in preds], fmt=_fold, vmin=-1, vmax=1,
                      transform=np.log2, resolved=res, col_gaps=gap, show_rows=show_labels)
    ax.set_ylim(len(groups) - 0.5, -0.95)
    _family_heads(ax, xs, preds)


def predictor_recall_grid(ax, t, cohort, groups, preds, labels, show_labels, condition="gnomad", k=1):
    """Recall at rank k when the causal variant is ranked by the predictor's score alone: difference from the reference.
    Red: found first less often than in the reference. Asterisk: the 95% interval excludes zero."""
    r = t["it5_predictor_recall"]
    r = r[(r.cohort == cohort) & (r.condition == condition) & (r.k == k) & (r.score == "observed")]
    vals, res = [], []
    for g in groups:
        row_v, row_r = [], []
        for p in preds:
            x = r[(r.group == g) & (r.predictor == p)]
            if x.empty or not np.isfinite(x.iloc[0].difference):
                row_v.append(np.nan); row_r.append(False); continue
            x = x.iloc[0]
            row_v.append(x.difference)
            row_r.append(bool(x.diff_ci_low > 0 or x.diff_ci_high < 0))
        vals.append(row_v); res.append(row_r)
    gap = [j for j, p in enumerate(preds) if p in PRED_AF][:1]
    xs, _ = S.heatmap(ax, vals, rows=labels, cols=preds, col_labels=[PRED_LABEL[p] for p in preds], fmt=_signed, vmin=-0.2,
                      vmax=0.2, resolved=res, col_gaps=gap, show_rows=show_labels, reverse=True)
    ax.set_ylim(len(groups) - 0.5, -0.95)
    _family_heads(ax, xs, preds)


def _p_tools(ax, t, cfg, cfg4, cohort, groups, labels, show_labels, label_margin=False):
    """Recall at rank 1 of each prioritisation tool, difference from the reference: bars from 0 with 95% whiskers, over the
    shaded equivalence margin. Open bar: Exomiser under the global rule (top row only)."""
    declared = {g: "+".join(v) for g, v in cfg4["fig4_reference"].items()}
    c = t["it5_recall_contrast"]
    c = c[(c.analysis_set == "union") & (c.cohort == cohort) & (c.k == 1)]
    S.rows(ax, labels, show=show_labels)
    S.band(ax, -MARGIN, MARGIN)
    vals = []
    series = [(tool, "grpmax") for tool in TOOLS] + ([("Exomiser", "global")] if cohort == "1KG" else [])
    for y, g in enumerate(groups):
        ref = cfg["ratio_reference_population"] if cohort == "1KG" else declared[g]
        xs = []
        for tool, rule in series:
            x = c[(c.group == g) & (c.tool == tool) & (c.metric == TOOL_METRIC[tool]) & (c.rule == rule) & (c.reference == ref)]
            xs.append(None if x.empty else x.iloc[0])
        ys = [y + o for o in S.offsets(len(series), 0.62)]
        ok = [i for i, x in enumerate(xs) if x is not None]
        S.hbars(ax, [ys[i] for i in ok], [xs[i].difference for i in ok], [xs[i].ci_low for i in ok], [xs[i].ci_high for i in ok],
                base=0.0, height=0.17 if len(series) == 4 else 0.2,
                colors=[TOOL_FILL[series[i][0]] if series[i][1] == "grpmax" else INK["surface"] for i in ok],
                edges=[TOOL_EDGE[series[i][0]] if series[i][1] == "grpmax" else INK["secondary"] for i in ok])
        vals += [xs[i].ci_low for i in ok] + [xs[i].ci_high for i in ok]
    S.ref_line(ax, 0, color=INK["secondary"])
    ax.set_xlim(*_pad(min(vals + [-MARGIN]), max(vals + [MARGIN]), 0.06))
    if label_margin:
        ax.text(0, -0.72, "equivalence margin", fontsize=5.4, color=INK["muted"], ha="center", va="center")


def _keys(fig, x0, x1, y, letters_change, letters_recall):
    S.colour_key(fig, x0, y, 30, vmin=-1, vmax=1, ticks=[-1, 0, 1], labels=["×0.5", "×1", "×2"],
                 title=f"Change across the cutoff ({letters_change})", left_word="ratio falls", right_word="ratio rises")
    S.colour_key(fig, x1, y, 30, vmin=-0.2, vmax=0.2, ticks=[-0.2, 0, 0.2], labels=[MINUS + "0.2", "0", "+0.2"],
                 title=f"Recall difference ({letters_recall})", left_word="lower in group", right_word="higher", reverse=True)


def it5_fig2(t, cfg, cfg4):
    fig = S.figure(140)
    _headers(fig)
    n = _hgdp_n(t)
    pops = _groups_1kg(cfg)
    absent = _absent(cfg, cfg4, exploratory=False)
    absent_labels = _row_labels(absent, n)
    row_tops, H = (20.0, 78.0), 31.0
    titles = ["Candidates", "Candidates after cutoff", "Ranking by score alone", "Ranking with phenotype"]

    S.row_title(fig, 2, 12.0, "Populations in the reference database", "compared with CEU")
    S.row_title(fig, 2, 70.0, "Groups absent from the reference database", "compared with controls from the same dataset")
    ax = []
    for r, preds in enumerate((PRED_FREE, PREDICTORS)):
        gap = any(p in PRED_AF for p in preds)
        ax.append([S.axes(fig, COLS[0], row_tops[r], COL_W, H),
                   _grid_axes(fig, COLS[1], row_tops[r], H, len(preds), gap),
                   _grid_axes(fig, COLS[2], row_tops[r], H, len(preds), gap),
                   S.axes(fig, COLS[3], row_tops[r], COL_W, H)])
    for r, letters in enumerate(("abcd", "efgh")):
        for c in range(4):
            _label_panel(fig, COLS[c], row_tops[r], letters[c], titles[c])

    _p_filter_1kg(ax[0][0], t, cfg)
    predictor_change_grid(ax[0][1], t, "1KG", pops, PRED_FREE, pops, False)
    predictor_recall_grid(ax[0][2], t, "1KG", pops, PRED_FREE, pops, False)
    _p_tools(ax[0][3], t, cfg, cfg4, "1KG", pops, pops, False, label_margin=True)
    _p_filter_absent(ax[1][0], t, cfg, cfg4, absent_labels)
    predictor_change_grid(ax[1][1], t, "HGDP", absent, PREDICTORS, absent_labels, False)
    predictor_recall_grid(ax[1][2], t, "HGDP", absent, PREDICTORS, absent_labels, False)
    _p_tools(ax[1][3], t, cfg, cfg4, "HGDP", absent, absent_labels, False)

    for r, ref in enumerate(("CEU", "controls")):
        ax[r][0].set_xlabel(f"Ratio to {ref}")
        ax[r][3].set_xlabel(f"Recall at rank 1,\ndifference from {ref}")

    ly = 124.0
    S.legend_block(fig, COLS[0] - 2, ly, "Frequency rule", [(FREQ_RULE_LABEL[r], dict(band=RULE_FILL[r])) for r in FREQ_RULES])
    _keys(fig, COLS[1] - 2, COLS[2] - 2, ly, "b, f", "c, g")
    S.text(fig, COLS[1] - 2, ly + 13.6, "* 95% CI excludes no difference (b, c, f, g)", fontsize=5.6, color=INK["muted"],
           va="baseline")
    S.legend_block(fig, COLS[3] - 2, ly, "Prioritisation tool",
                   [(t_, dict(band=TOOL_FILL[t_], **({"edge": TOOL_EDGE[t_]} if TOOL_EDGE[t_] else {}))) for t_ in TOOLS]
                   + [("Exomiser, global AF rule", dict(band=INK["surface"], edge=INK["secondary"]))])
    return fig


# ======================================================================================================================
# Fig. 3 — changing the reference
# ======================================================================================================================
COLS3 = [14.0, 57.5, 101.0, 144.5]
COL3_W = 33.0


def _n_axis(ax, grid, full=None):
    ax.set_xticks(range(len(grid)))
    lab = []
    for n in grid:
        if n == 0:
            lab.append("0")
        elif full is not None and n == full:
            lab.append("all")
        elif n in (10, 100):
            lab.append(str(n))
        elif n in (1000, 10000):
            lab.append(f"{n // 1000}k")
        else:
            lab.append("")
    ax.set_xticklabels(lab)
    ax.set_xlim(-0.4, len(grid) - 0.6)
    ax.set_xlabel("Genomes in the reference")


def _median_range(ax, xs, groups_of_values, color, lw=1.0, band=True, marker="o", ms=2.4, mfc=None, dodge=0.0):
    """Median over populations (line and markers) and their range (thin vertical bar per point, dodged per series)."""
    med = [float(np.median(v)) for v in groups_of_values]
    xd = [x + dodge for x in xs]
    if band:
        ax.vlines(xd, [min(v) for v in groups_of_values], [max(v) for v in groups_of_values], color=color, lw=0.6, alpha=0.75,
                  zorder=2)
    ax.plot(xd, med, "-", marker=marker, color=color, lw=lw, ms=ms, mfc=mfc or color, mec=INK["surface"], mew=0.3, zorder=3)


def _p_burden_n(ax, t, cfg):
    b = t["it4_fig3_burden"]
    b = b[(~b.is_full.astype(bool)) & (b.context == "standalone") & np.isclose(b.threshold, 0.01)]
    grid = sorted(int(n) for n in b.n.unique()); pos = {n: i for i, n in enumerate(grid)}
    per = []
    for p in cfg["populations_1kg"]:
        d = b[b.population == p].sort_values("n")
        ax.plot([pos[int(n)] for n in d.n], d.relative_burden, "-", color="#c4c4c0", lw=0.6, zorder=2)
    for n in grid:
        per.append(list(b[b.n == n].relative_burden))
    _median_range(ax, list(range(len(grid))), per, INK["primary"], band=False)
    ax.axhline(1, color=INK["rule"], lw=0.6, zorder=1)
    ax.set_yscale("log"); ax.set_yticks([1, 3, 10, 30], ["1", "3", "10", "30"]); ax.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
    _n_axis(ax, grid)
    ax.set_ylabel("Candidates, ratio to\nfull reference")


def _p_pred_burden_n(ax, t):
    f = t["it4_fig3_predictor"]
    f = f[f.domain == "within_domain"].copy()
    full = f.groupby("population").n.max()
    f = f[f.n != f.population.map(full)]
    grid = sorted(int(n) for n in f.n.unique())
    for p, dg in zip(PRED_FREE, (-0.16, 0, 0.16)):
        d = f[f.predictor == p]
        _median_range(ax, list(range(len(grid))), [list(d[d.n == n].relative_burden) for n in grid], PRED_COLOR[p],
                      marker=PRED_MARKER[p], dodge=dg)
    ax.axhline(1, color=INK["rule"], lw=0.6, zorder=1)
    ax.set_yscale("log"); ax.set_yticks([1, 3, 10], ["1", "3", "10"]); ax.yaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
    _n_axis(ax, grid)
    ax.set_ylabel("Candidates after cutoff,\nratio to full reference")


def _refsize(t):
    z = t["it5_refsize_recall"]
    z = z[z.k == 1].copy()
    z["x"] = np.where(z.is_full.astype(bool), -1, z.n.astype(int))
    grid = [n for n in sorted(z.x.unique()) if n >= 0] + ([-1] if (z.x == -1).any() else [])
    return z, grid


def _p_pred_recall_n(ax, t):
    z, grid = _refsize(t)
    for p, dg in zip(PRED_FREE, (-0.16, 0, 0.16)):
        d = z[z.tool == f"predictor:{p}"]
        _median_range(ax, list(range(len(grid))), [list(d[d.x == n].recall) for n in grid], PRED_COLOR[p], marker=PRED_MARKER[p],
                      dodge=dg)
    _n_axis(ax, grid, full=-1)
    ax.set_ylabel("Recall at rank 1")


def _p_exomiser_n(ax, t, cfg):
    z, grid = _refsize(t)
    z = z[z.tool == "Exomiser"]
    pos = {n: i for i, n in enumerate(grid)}
    for p in cfg["populations_1kg"]:
        d = z[z.population == p].sort_values("x", key=lambda s: s.map(pos))
        ax.plot([pos[x] for x in d.x], d.recall, "-", color="#c4c4c0", lw=0.6, zorder=2)
    _median_range(ax, list(range(len(grid))), [list(z[z.x == n].recall) for n in grid], INK["primary"], band=False)
    _n_axis(ax, grid, full=-1)
    ax.set_ylabel("Exomiser recall at rank 1")


LOCAL_FILL = {"gnomad": "#cfcfca", "faf95": RULE_COLOR["faf95"], "point_af": RULE_COLOR["point_af"]}


def _p_local_burden(ax, t, cfg, cfg4):
    """Share of variants that remain candidates with gnomAD only and with the local panel under each rule (bars from 0)."""
    groups = P4._groups(cfg, cfg4, exploratory=False)
    rb = t["it4_rescue_burden"]
    S.rows(ax, [NAMES[g] for g in groups])
    n_absent = len(groups) - len(cfg["same_callset_controls"])
    ax.axhline(n_absent - 0.5, color=INK["secondary"], lw=0.5, zorder=1)
    xmax = 0
    for y, g in enumerate(groups):
        a = rb[(rb.group == g) & (rb.panel == "gnomad_only")].iloc[0].pct_surviving
        v = [a] + [rb[(rb.group == g) & (rb.panel == "pruned") & (rb.local_rule == r)].iloc[0].pct_surviving for r in ("faf95", "point_af")]
        S.hbars(ax, [y + o for o in S.offsets(3, 0.56)], v, base=0.0, height=0.2,
                colors=[LOCAL_FILL[k] for k in ("gnomad", "faf95", "point_af")])
        n = rb[(rb.group == g) & (rb.panel == "pruned")].panel_n.iloc[0]
        ax.text(a, y - 0.19, f"  n = {n:.0f}", fontsize=5.4, color=INK["muted"], ha="left", va="center")
        xmax = max(xmax, a)
    ax.set_xlim(0, xmax * 1.35)
    ax.set_xlabel("Variants remaining (%)")


def _pair_rows(groups):
    """Two rows per group (gnomAD only, then with the panel under the FAF rule) and the group's centre for aligned bar panels."""
    labels, gaps = [], []
    for k, g in enumerate(groups):
        labels += ["no panel", "+ panel"]
        if k:
            gaps.append(2 * k)
    return labels, gaps


def _pair_grid(ax, groups, preds, get, *, fmt, vmin, vmax, transform=None, reverse=False, show_rows=True, panel="faf95"):
    vals, res = [], []
    for g in groups:
        for cond in (LOCAL["gnomad"], LOCAL[panel]):
            row_v, row_r = [], []
            for p in preds:
                v = get(g, p, cond)
                row_v.append(np.nan if v is None else v[0])
                row_r.append(False if v is None else bool(v[1]))
            vals.append(row_v); res.append(row_r)
    labels, gaps = _pair_rows(groups)
    gap = [j for j, p in enumerate(preds) if p in PRED_AF][:1]
    xs, ys = S.heatmap(ax, vals, rows=labels, cols=preds, col_labels=[PRED_LABEL[p] for p in preds], fmt=fmt, vmin=vmin,
                       vmax=vmax, transform=transform, resolved=res, col_gaps=gap, row_gaps=gaps, show_rows=show_rows,
                       reverse=reverse)
    for tick in ax.get_yticklabels():
        tick.set_color(INK["muted"]); tick.set_fontsize(5.6)
    ax.set_ylim(ys[-1] + 0.5, -0.95)
    _family_heads(ax, xs, preds)
    if show_rows:
        for k, g in enumerate(groups):
            ax.text(-0.42, (ys[2 * k] + ys[2 * k + 1]) / 2, NAMES[g], transform=ax.get_yaxis_transform(), ha="right", va="center",
                    fontsize=6, color=INK["primary"])
    return ys


def _p_local_ratio(ax, t, groups, panel="faf95", show_rows=True):
    """Candidates after each predictor's cutoff, ratio to controls, with gnomAD only and with the panel under the FAF rule."""
    s = t["it5_stage_ratio"]; s = s[(s.cohort == "HGDP") & (s.domain == "within_domain") & (s.score == "observed")]

    def get(g, p, cond):
        r = s[(s.group == g) & (s.condition == cond) & (s.predictor == p)]
        if r.empty:
            return None
        r = r.iloc[0]
        return r.ratio, (r.ci_low > 1 or r.ci_high < 1)

    return _pair_grid(ax, groups, PREDICTORS, get, fmt=_fold, vmin=-2, vmax=2, transform=np.log2, panel=panel, show_rows=show_rows)


def _p_local_recall(ax, t, groups, panel="faf95"):
    r = t["it5_predictor_recall"]; r = r[(r.cohort == "HGDP") & (r.k == 1) & (r.score == "observed")]

    def get(g, p, cond):
        x = r[(r.group == g) & (r.predictor == p) & (r.condition == cond)]
        if x.empty or not np.isfinite(x.iloc[0].difference):
            return None
        x = x.iloc[0]
        return x.difference, (x.diff_ci_low > 0 or x.diff_ci_high < 0)

    return _pair_grid(ax, groups, PREDICTORS, get, fmt=_signed, vmin=-0.2, vmax=0.2, reverse=True, show_rows=False, panel=panel)


def _p_local_gain(ax, t, groups, ys):
    """Gain in Exomiser recall at rank 1 beyond the controls' gain, per rule; bars centred on each group's pair of grid rows."""
    rr = t["it5_rescue_recall"]
    rr = rr[(rr.analysis_set == "union") & (rr.metric == "gene") & (rr.k == 1) & (rr.tool == "Exomiser")]
    centres = [(ys[2 * k] + ys[2 * k + 1]) / 2 for k in range(len(groups))]
    for k, c in enumerate(centres):
        if k % 2 == 0:
            ax.axhspan(ys[2 * k] - 0.5, ys[2 * k + 1] + 0.5, color=INK["zebra"], lw=0, zorder=0)
    vals = []
    for c, g in zip(centres, groups):
        xs = [rr[(rr.group == g) & (rr.rescue_rule == LOCAL[r])].iloc[0] for r in ("faf95", "point_af")]
        S.hbars(ax, [c - 0.32, c + 0.32], [x.did_vs_reference for x in xs], [x.did_ci_low for x in xs], [x.did_ci_high for x in xs],
                base=0.0, height=0.5, colors=[LOCAL_FILL["faf95"], LOCAL_FILL["point_af"]])
        vals += [x.did_ci_low for x in xs] + [x.did_ci_high for x in xs]
    ax.plot([0, 0], [ys[0] - 0.5, ys[-1] + 0.5], color=INK["secondary"], lw=0.6, zorder=1)
    ax.set_ylim(ys[-1] + 0.5, -0.95)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlim(*_pad(min(vals + [0]), max(vals), 0.08))
    ax.set_xlabel("Gain in recall at rank 1,\nbeyond the controls' gain")


def _p_rule_explainer(fig, t, x, y):
    """How each rule decides with the smallest common panel: a variant seen in k copies is kept or removed."""
    h = t["it4_rescue_harm_analytic"]
    n9 = 9 if (h.panel_n == 9).any() else int(sorted(h.panel_n.unique())[0])
    need = {r: int(h[(h.panel_n == n9) & (h.local_rule == r)].min_local_ac.iloc[0]) for r in ("point_af", "faf95")}
    ov = S.overlay(fig)
    ov.text(x, y, f"A variant seen in a panel of {n9} ({2 * n9} chromosomes)", fontsize=6.3, fontweight="bold", va="baseline",
            color=INK["primary"])
    cw, ch, x0, y0 = 13.0, 5.2, x + 24, y + 3.2
    for j, k in enumerate((0, 1, 2, 3)):
        ov.text(x0 + j * cw + cw / 2, y0 + 2.2, f"{k}{'+' if k == 3 else ''} {'copy' if k == 1 else 'copies'}", fontsize=5.8,
                ha="center", va="center", color=INK["secondary"])
    for i, r in enumerate(("point_af", "faf95")):
        yy = y0 + 4.2 + i * (ch + 1.2)
        ov.text(x0 - 2, yy + ch / 2, {"point_af": "naive rule", "faf95": "FAF rule"}[r], fontsize=6.2, ha="right",
                va="center", color=RULE_COLOR[r], fontweight="bold")
        for j, k in enumerate((0, 1, 2, 3)):
            filtered = k >= need[r]
            ov.add_patch(FancyBboxPatch((x0 + j * cw + 0.6, yy), cw - 1.2, ch, boxstyle="round,pad=0,rounding_size=0.8",
                                        facecolor=RULE_COLOR[r] if filtered else "#ecece8", lw=0, zorder=2))
            ov.text(x0 + j * cw + cw / 2, yy + ch / 2, "removed" if filtered else "kept", fontsize=5.9, ha="center", va="center",
                    color="white" if filtered else INK["secondary"], zorder=3)
    ov.text(x, y0 + 4.2 + 2 * (ch + 1.2) + 2.6,
            "If panel members carry the patient's causal variant, a removed cell means a missed diagnosis.",
            fontsize=5.8, color=INK["secondary"], va="top")


def _p_harm(ax, t):
    h = t["it4_rescue_harm_analytic"]
    ns = sorted(h.panel_n.unique())
    show = [n for n in ns if n in (9, 26, 100)] or ns[:3]
    qs = sorted(h.founder_af.unique())
    ax.axvspan(0.01, max(qs) * 1.15, color=INK["zebra"], lw=0, zorder=0)
    ax.text(0.0105, 1.02, "at or above the 1% threshold", fontsize=5.4, color=INK["muted"], va="bottom", ha="left",
            transform=__import__("matplotlib").transforms.blended_transform_factory(ax.transData, ax.transAxes))
    styles = dict(zip(show, ("-", (0, (3.2, 1.6)), (0, (1, 1.3)))))
    for n in show:
        for r in ("faf95", "point_af"):
            d = h[(h.panel_n == n) & (h.local_rule == r)].sort_values("founder_af")
            ax.plot(d.founder_af, d.p_filtered, ls=styles[n], color=RULE_COLOR[r], lw=1.0, marker="o", ms=1.8, zorder=3)
    ax.set_xscale("log")
    ax.set_xticks(qs, [f"{100 * q:g}%" for q in qs]); ax.xaxis.set_minor_locator(__import__("matplotlib").ticker.NullLocator())
    ax.set_xlim(min(qs) / 1.15, max(qs) * 1.15)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("Frequency of the causal variant in the group")
    ax.set_ylabel("Probability that the panel\nremoves the causal variant")
    return show, styles


def it5_fig3(t, cfg, cfg4):
    fig = S.figure(192)
    S.step_header(fig, COLS3[0] - 2, COLS3[0] + COL3_W, 1.5, 1, "Frequency filter", "frequency")
    S.step_header(fig, COLS3[1] - 2, COLS3[2] + COL3_W, 1.5, 2, "Variant effect predictors", "predictor")
    S.step_header(fig, COLS3[3] - 2, COLS3[3] + COL3_W, 1.5, 3, "Gene prioritisation", "prioritisation")

    # row 1: own-population reference size
    top1, H1 = 20.0, 31.0
    S.row_title(fig, 2, 12.0, "Reference built from the population's own ancestry group", "frequency threshold 1%")
    titles1 = ["Candidates", "Candidates after cutoff", "Ranking by score alone", "Ranking with phenotype"]
    a = [S.axes(fig, COLS3[c], top1, COL3_W, H1) for c in range(4)]
    for c, letter in enumerate("abcd"):
        _label_panel(fig, COLS3[c] - 7, top1, letter, None)
        S.panel_title(fig, COLS3[c] - 2.5, top1 - 2.6, titles1[c])
    _p_burden_n(a[0], t, cfg)
    _p_pred_burden_n(a[1], t)
    _p_pred_recall_n(a[2], t)
    _p_exomiser_n(a[3], t, cfg)
    S.legend_block(fig, COLS3[1] - 2.5, 64.0, None,
                   [(PRED_LABEL[p], dict(marker=PRED_MARKER[p], color=PRED_COLOR[p], ms=3.0, ls="-", lw=1.0)) for p in PRED_FREE]
                   + [("single population (a, d)", dict(ls="-", color="#c4c4c0", lw=0.8))], ncol=4, col_width=25)

    # row 2: local panel for groups absent from gnomAD
    top2, H2 = 82.0, 34.0
    S.row_title(fig, 2, 74.0, "Local panel for groups absent from the reference database", "compared with controls from the same dataset")
    groups = _absent(cfg, cfg4, exploratory=False)
    x_e, w_e = 16.0, 29.0
    x_f, x_g, x_h = 72.0, 110.5, 151.0
    e = S.axes(fig, x_e, top2, w_e, H2)
    f = _grid_axes(fig, x_f, top2, H2, len(PREDICTORS), gap=True)
    g = _grid_axes(fig, x_g, top2, H2, len(PREDICTORS), gap=True)
    h = S.axes(fig, x_h, top2, 177.5 - x_h, H2)
    for x, letter, title, dx in ((x_e, "e", "Candidates", 0), (x_f - 22, "f", "Candidates after cutoff", 0),
                                 (x_g, "g", "Ranking by score alone", 0), (x_h, "h", "Exomiser recall gain", 0)):
        _label_panel(fig, x + dx, top2, letter, title)
    _p_local_burden(e, t, cfg, cfg4)
    ys = _p_local_ratio(f, t, groups)
    _p_local_recall(g, t, groups)
    _p_local_gain(h, t, groups, ys)

    ly = 132.0
    S.legend_block(fig, x_e - 3, ly, "Reference", [(RULE_LABEL[k].replace("local ", ""), dict(band=LOCAL_FILL[k]))
                                                   for k in ("gnomad", "faf95", "point_af")])
    S.colour_key(fig, x_f - 12, ly, 30, vmin=-2, vmax=2, ticks=[-2, 0, 2], labels=["×0.25", "×1", "×4"],
                 title="Ratio to controls (f)", left_word="fewer candidates", right_word="more")
    S.colour_key(fig, x_g + 4, ly, 30, vmin=-0.2, vmax=0.2, ticks=[-0.2, 0, 0.2], labels=[MINUS + "0.2", "0", "+0.2"],
                 title="Recall difference (g)", left_word="lower in group", right_word="higher", reverse=True)
    S.text(fig, x_h, ly + 3.0, "* 95% CI excludes\nno difference", fontsize=5.6, color=INK["muted"], va="top")

    # row 3: cost
    top3 = 157.0
    S.panel_letter(fig, 1.5, top3 - 2.6, "i")
    S.panel_title(fig, 6.0, top3 - 2.6, "Risk of removing a causal variant")
    _p_rule_explainer(fig, t, 6.0, top3 + 3.0)
    hx = S.axes(fig, 116, top3 + 1.0, 61, 21)
    show, styles = _p_harm(hx, t)
    S.legend_block(fig, 119, top3 + 3.0, None, [(f"panel of {n}", dict(ls=styles[n], color=INK["secondary"], lw=1.0))
                                                for n in show], dy=2.8)
    return fig


FIGURES_IT5 = {
    "it5_fig1": (it5_fig1, ["it5_catalogue_branches", "it4_recall_by_rule"]),
    "it5_fig2": (it5_fig2, ["fig2_disparity", "it5_stage_ratio", "it5_predictor_recall", "it5_recall_contrast"]),
    "it5_fig3": (it5_fig3, ["it4_fig3_burden", "it4_fig3_predictor", "it5_refsize_recall", "it5_stage_ratio", "it5_predictor_recall",
                            "it4_rescue_burden", "it5_rescue_recall", "it4_rescue_harm_analytic"]),
}
