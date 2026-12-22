"""Figure panels for iteration 3. Every function reads contract-validated tables only.

Each figure function takes the dict of tables (``contracts.load``) and the iteration-3 config, and returns a matplotlib
Figure. Panels are drawn by ``_p_*`` helpers so a panel that moves between a main and a supplementary figure is drawn by
the same code. Nothing here types a result number: all plotted values and annotations come from the tables or from the
configuration.
"""

from __future__ import annotations

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import MaxNLocator

from equip_rd.figures import style
from equip_rd.figures.style import CONTROL, INK, OUT_OF_REFERENCE

WIDTH = 7.2  # inches; double-column journal width

STAGE_LABELS = {
    "intrinsic": "Intrinsic",
    "frequency": "Frequency\nrule",
    "predictor_no_af": "Predictor\n(no-AF)",
    "predictor_af_input": "Predictor\n(AF-input)",
}
RULE_LABELS = {"global": "Global AF", "grpmax": "Group-max AF", "faf95": "fafmax95"}
CLASS_LABELS = {"af_input": "AF as model input", "no_af": "No AF input", "training_informed": "Training-informed"}
CLASS_SHORT = {"af_input": "AF input", "no_af": "no AF input", "training_informed": "training-informed"}
CLASS_GLYPH = {"af_input": "●", "no_af": "○", "training_informed": "◆"}
# marker per predictor class, shared by Fig 1 (glyphs), Fig 2c, Fig 3b and the predictor supplement
CLASS_MARKER = {"af_input": dict(marker="o", filled=True), "no_af": dict(marker="o", filled=False),
                "training_informed": dict(marker="D", filled=True)}
CLASS_LINE = {"af_input": "-", "no_af": "--", "training_informed": ":"}
PRED_SHORT = {"BayesDel_addAF": "BayesDel\naddAF", "BayesDel_noAF": "BayesDel\nnoAF", "AlphaMissense": "Alpha-\nMissense"}


# --------------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------------
def _direct_labels(ax, points: list[tuple[float, float, str, str]], *, dx: float = 6) -> None:
    """Label line ends at the right, nudged apart vertically so labels never overlap."""
    if not points:
        return
    ax.get_xlim(), ax.get_ylim()  # force autoscale before using the data transform
    ax.set_autoscale_on(False)
    trans = ax.transData
    disp = [(trans.transform((x, y)), text, color) for x, y, text, color in points]
    disp.sort(key=lambda d: d[0][1])
    min_gap = 8.5  # points
    ys = []
    for (xy, _t, _c) in disp:
        y = xy[1]
        if ys and y - ys[-1] < min_gap:
            y = ys[-1] + min_gap
        ys.append(y)
    inv = trans.inverted()
    for (xy, text, color), y in zip(disp, ys):
        x_data, y_data = inv.transform((xy[0], y))
        ax.annotate(text, xy=(x_data, y_data), xytext=(dx, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=6.5, color=INK["secondary"], annotation_clip=False)


def _errorbar_h(ax, x, y, lo, hi, color, **kw):
    ax.hlines(y, lo, hi, color=color, lw=1.0, alpha=0.9, zorder=2)
    ax.plot(x, y, "o", color=color, ms=4.2, zorder=3, markeredgecolor=style.SURFACE, markeredgewidth=0.6, **kw)


def _class_marker(cls: str, color: str) -> dict:
    m = CLASS_MARKER[cls]
    return dict(marker=m["marker"], mfc=color if m["filled"] else style.SURFACE, mec=color, mew=0.8)


def _legend_handles(items: list[tuple[str, dict]]) -> list[Line2D]:
    return [Line2D([0], [0], label=label, **kw) for label, kw in items]


def _pop_legend(pops, colors) -> list[Line2D]:
    return _legend_handles([(p, dict(color=colors[p], marker="o", ms=3)) for p in pops])


def _group_label(cfg, g):
    if g == "CONTROLS":
        return "Controls (pooled)"
    allg = {**cfg["out_of_reference_groups"], **cfg["same_callset_controls"]}
    return allg[g]["label"] if g in allg else g


def _share_x(axes):
    lo = min(a.get_xlim()[0] for a in axes)
    hi = max(a.get_xlim()[1] for a in axes)
    for a in axes:
        a.set_xlim(lo, hi)


def _share_y(axes):
    lo = min(a.get_ylim()[0] for a in axes)
    hi = max(a.get_ylim()[1] for a in axes)
    for a in axes:
        a.set_ylim(lo, hi)


def _n_axis(ax, grid, zero_x):
    ticks = [zero_x] + [g for g in grid if g in (10, 100, 1000, 10000)]
    ax.set_xscale("log")
    ax.set_xticks(ticks, ["0"] + [f"{g:,}" if g < 10000 else "10k" for g in ticks[1:]])
    ax.minorticks_off()


# --------------------------------------------------------------------------------------------
# Fig 1 — design schematic (built from the configuration; not data)
# --------------------------------------------------------------------------------------------
def fig1(cfg: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 4.25))
    _draw_design(fig.add_axes([0, 0, 1, 1]), cfg)
    return fig


def _draw_design(ax, cfg: dict, *, tags=("→ Fig. 3", "→ Fig. 4", "→ Supp."),
                 note="Phenotype-only controls rank\nwithout the genome (Supp.).", catalogue_lines=None,
                 oor_chips=None, rescue_lines=None, ranking_note="(DeepRare: disease level)") -> None:
    """The design schematic on one axes (aspect 100:59). ``tags`` label the three perturbation boxes; ``note`` is the
    text under the perturbation remark. The keyword overrides (catalogue lines, out-of-reference chips, rescue lines,
    ranking note) let a later iteration redraw the schematic; left as None they give the iteration-3 figure."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 59)
    ax.axis("off")
    line_h = 1.62

    def stage_box(x, y, w, h, title, sections, kind, tag=None):
        fill, band, ink = style.STAGE[kind]
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                    linewidth=0.9, edgecolor=band, facecolor=fill))
        ax.add_patch(FancyBboxPatch((x, y + h - 4.0), w, 4.0, boxstyle="round,pad=0,rounding_size=1.0",
                                    linewidth=0, facecolor=band))
        ax.add_patch(plt.Rectangle((x, y + h - 4.0), w, 1.2, linewidth=0, facecolor=band))
        ax.text(x + 1.0, y + h - 2.0, title, fontsize=7.0, fontweight="bold", va="center", color=ink)
        if tag:
            ax.text(x + w - 1.0, y + h - 2.0, tag, fontsize=6.2, va="center", ha="right", color=ink)
        cy = y + h - 5.3
        for i, (head, lines) in enumerate(sections):
            if i:
                ax.plot([x + 1.0, x + w - 1.0], [cy + 0.7, cy + 0.7], color=band, lw=0.7)
                cy -= 0.45
            if head:
                ax.text(x + 1.0, cy, head.upper(), fontsize=5.0, fontweight="bold", va="top", color=ink, alpha=0.85)
                cy -= line_h
            for ln in lines:
                color = INK["secondary"]
                if isinstance(ln, tuple):
                    ln, color = ln
                ax.text(x + 1.0, cy, ln, fontsize=5.8, va="top", color=color)
                cy -= line_h
            cy -= 0.5

    def chips(x, y, items, per_row=3, dx=7.2):
        for i, (label, color) in enumerate(items):
            cx, cyy = x + (i % per_row) * dx, y - (i // per_row) * line_h
            ax.plot(cx, cyy - 0.55, "o", ms=4.2, color=color, mec="white" if color != CONTROL else CONTROL, mew=0.4)
            ax.text(cx + 1.0, cyy, label, fontsize=5.8, va="top", color=INK["secondary"])

    def heading(x, y, text):
        ax.text(x, y, text, fontsize=5.0, fontweight="bold", color=style.STAGE["input"][2], va="top")

    def arrow(x0, y0, x1, y1, color=INK["muted"], ls="-", lw=0.9):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7,
                                     color=color, lw=lw, linestyle=ls, shrinkA=0, shrinkB=0))

    cat = cfg["catalogue"]
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    oor = cfg["out_of_reference_groups"]
    ctrl = cfg["same_callset_controls"]
    prof = cfg["phenotype_profiles"]["sampled"]
    by_class: dict[str, list[str]] = {}
    for name, cls in cfg["predictors"].items():
        by_class.setdefault(cls, []).append(name)

    top = 53.5
    ax.text(1, 58.4, "INPUTS", fontsize=5.6, fontweight="bold", color=INK["muted"], va="top")
    ax.text(42, 58.4, "PIPELINE STAGES  (each measured per population, relative to "
            f"{cfg['ratio_reference_population']})", fontsize=5.6, fontweight="bold", color=INK["muted"], va="top")

    # inputs
    if catalogue_lines is None:
        catalogue_lines = [f"{cat['n_diseases']} diseases, one causal gene each",
                           f"{cat['per_stratum']} per AD/AR × missense/nonsense",
                           f"≥{cat['min_per_primary_hpo_branch']} per HPO organ system",
                           "ClinVar time split (new since 2024)"]
    stage_box(1, 39.5, 23.5, top - 39.5, "Case catalogue", [("", catalogue_lines)], "input")
    stage_box(1, 3, 23.5, 34.5, "Background genomes", [], "input")
    yb = 3 + 34.5 - 5.4
    heading(2.0, yb, f"1000 GENOMES (NYGC), {cfg['backgrounds_per_1kg_population']} EACH")
    chips(2.6, yb - line_h, [(p, colors[p]) for p in pops])
    yb -= line_h * 3.7
    heading(2.0, yb, "HGDP, ABSENT FROM gnomAD")
    if oor_chips is None:
        oor_chips = [(f"{v['label']} ({v['n']})", OUT_OF_REFERENCE) for v in oor.values()]
    chips(2.6, yb - line_h, oor_chips, per_row=1)
    yb -= line_h * (len(oor_chips) + 1.7)
    heading(2.0, yb, "HGDP SAME-CALLSET CONTROLS")
    chips(2.6, yb - line_h, [(v["label"].split(" (")[0], CONTROL) for v in ctrl.values()], per_row=3)

    # spike-in
    stage_box(27, 24, 12.5, 15.5, "Spike-in", [
        ("", ["one causal variant", "per case × background,", "genotype set by", "inheritance mode"])], "input")
    arrow(24.8, 44, 27.3, 37)
    arrow(24.8, 22, 27.3, 27)

    # stages
    y0 = 21.5
    h = top - y0
    stage_box(42, y0, 18, h, "1  Frequency filter", [
        ("Reference", ["gnomAD v4.1 exomes"]),
        ("Rule", [", ".join(RULE_LABELS[r] for r in cfg["frequency_rules"][:2]) + ",",
                  *[RULE_LABELS[r] for r in cfg["frequency_rules"][2:]],
                  f"AF < {cfg['primary_threshold']:g}; leave-self-out (1000 G)"]),
        ("Measured", ["candidate burden", "causal variant kept"])], "frequency")
    pred_lines = []
    for c, names in by_class.items():
        pred_lines += [(f"{CLASS_GLYPH[c]} {CLASS_LABELS[c]}", style.STAGE["predictor"][2]), "   " + ", ".join(names)]
    stage_box(62, y0, 18, h, "2  Effect predictors", [
        ("Predictors", pred_lines),
        ("Rule", ["published cutoff; unscored kept"]),
        ("Measured", ["candidate burden"])], "predictor")
    tools = cfg["ranking_tools"]
    stage_box(82, y0, 17, h, "3  Ranking", [
        ("Tools", [", ".join(tools)]),
        ("Input", ["filtered candidates +", f"HPO profile ({prof['n_terms']} terms,", f"scramble {prof['scramble_factor']:g})"]),
        ("Measured", ["rank of the causal gene", "recall@" + ", ".join(str(k) for k in cfg["recall_k"]),
                      *([ranking_note] if isinstance(ranking_note, str) else ranking_note)])], "ranking")
    arrow(39.8, 31.75, 41.9, 31.75)
    arrow(60.2, 37.5, 61.9, 37.5)
    arrow(80.2, 37.5, 81.9, 37.5)

    # phenotype terms go straight to the ranking stage
    ph = style.STAGE["ranking"][2]
    ax.plot([24.8, 26.2, 26.2, 90.5], [52.0, 52.0, 55.6, 55.6], color=ph, lw=0.9, alpha=0.8)
    arrow(90.5, 55.6, 90.5, 53.6, color=ph)
    ax.text(58, 55.9, "HPO terms of the disease (phenotype input)", fontsize=5.6, color=ph, ha="center", va="bottom")

    # perturbations of the stage-1 reference
    grid = cfg["reference_size_grid"]
    pk = "perturbation"
    stage_box(42, 3, 18, 13.5, "Reference size", [
        ("", ["own-population component only", f"N = {grid[0]:,} … {grid[-1]:,} + full",
              "standalone and augmenting"])], pk, tag=tags[0])
    stage_box(62, 3, 18, 13.5, "Out of reference", [
        ("", rescue_lines or ["groups gnomAD lacks", "+ local leave-one-out panel", "  of the same group (rescue)"])],
        pk, tag=tags[1])
    stage_box(82, 3, 17, 13.5, "Threshold curve", [
        ("", [f"AF {cfg['threshold_grid'][0]:g} … {cfg['threshold_grid'][-1]:g}", "resolution floor 1/(2·AN)"])],
        pk, tag=tags[2])
    pc = style.STAGE[pk][2]
    for x0 in (51, 71, 90.5):
        arrow(x0, 16.7, 51, 21.3, color=pc, ls="--", lw=0.8)
    ax.text(27, 11, "Perturbations change only\nthe stage-1 reference;\nstages 2–3 re-run unchanged.\n\n" + note,
            fontsize=5.6, color=INK["secondary"], va="center")


# --------------------------------------------------------------------------------------------
# panels: frequency and predictor stages (Fig 2)
# --------------------------------------------------------------------------------------------
def _p_funnel(ax, t, cfg, label):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    rules = cfg["frequency_rules"]
    f = t["fig2_funnel"]
    stages = ["intrinsic", "frequency", "predictor_no_af"]
    primary_rule = "grpmax" if "grpmax" in rules else rules[0]
    ends = []
    for p in pops:
        d = f[(f.population == p) & (f.rule == primary_rule)].set_index("stage").loc[stages]
        ax.plot(range(len(stages)), d.median_candidates, "-o", color=colors[p], ms=3.5)
        ends.append((len(stages) - 1, d.median_candidates.iloc[-1], p, colors[p]))
    ax.set_yscale("log")
    ax.set_xticks(range(len(stages)), [STAGE_LABELS[s] for s in stages])
    ax.set_xlim(-0.2, len(stages) - 0.4)
    ax.set_ylabel("Median candidates per case")
    ax.set_title(f"Candidate funnel ({RULE_LABELS[primary_rule]} < {cfg['primary_threshold']:g})", loc="left")
    _direct_labels(ax, ends)
    style.panel_label(ax, label)


def _p_disparity(fig, spec, t, cfg, label):
    pops = cfg["populations_1kg"]
    ref = cfg["ratio_reference_population"]
    colors = style.population_colors(pops)
    rules = cfg["frequency_rules"]
    sub = spec.subgridspec(1, len(rules), wspace=0.12)
    dsp = t["fig2_disparity"]
    stages_b = list(STAGE_LABELS)
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(rules))]
    for i, (axb, rule) in enumerate(zip(axes, rules)):
        for p in [p for p in pops if p != ref]:
            d = dsp[(dsp.population == p) & (dsp.rule == rule)].set_index("stage").loc[stages_b]
            x = np.arange(len(stages_b))
            axb.plot(x, d.ratio_vs_ref, "-o", color=colors[p], ms=3)
            axb.vlines(x, d.ci_low, d.ci_high, color=colors[p], lw=0.8, alpha=0.8)
        axb.axhline(1, color=INK["muted"], lw=0.8, ls=":")
        axb.set_yscale("log", base=2)
        axb.set_xticks(range(len(stages_b)), ["Intrinsic", "Frequency", "Pred. no-AF", "Pred. AF-in"],
                       fontsize=5.8, rotation=50, ha="right", rotation_mode="anchor")
        axb.set_title(RULE_LABELS[rule], loc="left", fontsize=7)
        if i:
            axb.tick_params(labelleft=False)
        else:
            axb.set_ylabel(f"Candidates relative to {ref}")
    _share_y(axes)
    axes[-1].legend(handles=_pop_legend([p for p in pops if p != ref], colors),
                    loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1.2)
    style.panel_label(axes[0], label)


def _p_predictor_shift(fig, spec, t, cfg, label):
    """One small panel per predictor (name and AF class in the title); populations on the y axis."""
    pops = cfg["populations_1kg"]
    ref = cfg["ratio_reference_population"]
    colors = style.population_colors(pops)
    sh = t["fig2_predictor_shift"]
    order = [p for p in pops if p != ref]
    preds = list(cfg["predictors"])
    sub = spec.subgridspec(1, len(preds), wspace=0.1)
    axes = [fig.add_subplot(sub[0, j]) for j in range(len(preds))]
    for j, (ax, pred) in enumerate(zip(axes, preds)):
        cls = cfg["predictors"][pred]
        for yi, p in enumerate(order):
            r = sh[(sh.population == p) & (sh.predictor == pred)].iloc[0]
            ax.hlines(yi, r.ci_low, r.ci_high, color=colors[p], lw=0.9)
            ax.plot(r.delta_log2_ratio, yi, ls="", ms=4.2, **_class_marker(cls, colors[p]))
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_yticks(range(len(order)), order if j == 0 else [])
        ax.set_ylim(len(order) - 0.5, -0.5)
        ax.xaxis.set_major_locator(MaxNLocator(3, symmetric=True))
        ax.tick_params(axis="x", labelsize=5.6)
        ax.set_title(pred, loc="left", fontsize=6.2, pad=9)
        ax.text(0, 1.015, f"{CLASS_GLYPH[cls]} {CLASS_SHORT[cls]}", transform=ax.transAxes, fontsize=5.6,
                fontweight="normal", color=INK["secondary"], va="bottom")
    _share_x(axes)
    axes[len(axes) // 2].set_xlabel(f"Change in log2 disparity vs {ref} across the predictor stage")
    style.panel_label(axes[0], label, x=-0.55, y=1.1)
    return axes


def _p_recall(fig, spec, t, cfg, label, *, phenotype_only=False):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    rec = t["fig2_recall"]
    tools = [x for x in cfg["ranking_tools"] if x in set(rec.tool)]       # tools not yet run are not drawn
    sub = spec.subgridspec(1, len(tools), wspace=0.08)
    ks = cfg["recall_k"]
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(tools))]
    pheno = t.get("fig2_phenotype_only")
    for i, (axd, tool) in enumerate(zip(axes, tools)):
        d0 = rec[(rec.tool == tool) & (rec.metric == "gene")]
        ks_t = [k for k in ks if k in set(d0.k)]                 # DeepRare returns five ranked answers: no rank 10
        pos = [ks.index(k) for k in ks_t]
        for p in pops:
            d = d0[d0.population == p].set_index("k").loc[ks_t]
            axd.plot(pos, d.recall, "-o", color=colors[p], ms=3)
        if phenotype_only and pheno is not None:
            ph = pheno[pheno.tool.str.startswith(tool)]
            if not ph.empty:
                phk = ph.set_index("k").loc[[k for k in ks_t if k in set(ph.k)]]
                axd.plot([ks.index(k) for k in phk.index], phk.recall, "--", color=INK["primary"], lw=1.1,
                         marker="s", ms=3, mfc=style.SURFACE)
        axd.set_xlim(-0.3, len(ks) - 0.7)
        axd.set_xticks(range(len(ks)), [f"@{k}" for k in ks])
        axd.set_ylim(0, 1.0)
        axd.set_title(tool + (" (disease)" if tool == "DeepRare" else ""), loc="left", fontsize=7)
        if i:
            axd.tick_params(labelleft=False)
        else:
            axd.set_ylabel("Recall (gene; disease for DeepRare)")
    handles = _pop_legend(pops, colors)
    if phenotype_only:
        handles.append(Line2D([0], [0], color=INK["primary"], ls="--", marker="s", ms=3, mfc=style.SURFACE,
                              label="phenotype only"))
    lax = axes[1] if phenotype_only and len(axes) > 1 else axes[-1]     # the phenotype-only line runs low in the last panel
    lax.legend(handles=handles, loc="lower right" if phenotype_only else "lower left", ncol=2, handlelength=1.0,
               columnspacing=0.8, fontsize=5.8)
    style.panel_label(axes[0], label)
    return axes


def fig2(t: dict, cfg: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.3))
    rows = fig.add_gridspec(2, 1, hspace=0.62, left=0.08, right=0.97, top=0.95, bottom=0.09)
    top = rows[0].subgridspec(1, 2, width_ratios=[1, 1.45], wspace=0.32)
    bottom = rows[1].subgridspec(1, 2, width_ratios=[1.35, 1], wspace=0.22)
    _p_funnel(fig.add_subplot(top[0, 0]), t, cfg, "a")
    _p_disparity(fig, top[0, 1], t, cfg, "b")
    _p_predictor_shift(fig, bottom[0, 0], t, cfg, "c")
    _p_recall(fig, bottom[0, 1], t, cfg, "d")
    return fig


# --------------------------------------------------------------------------------------------
# panels: own-population reference size N (Fig 3)
# --------------------------------------------------------------------------------------------
def _p_burden_n(fig, spec, t, cfg, label):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    comp = cfg["exemplar_component"]
    grid = cfg["reference_size_grid"]
    zero_x = 3.0
    floor_n = 1 / (2 * cfg["primary_threshold"])
    sub = spec.subgridspec(2, 3, hspace=0.45, wspace=0.12)
    b = t["fig3_burden"]
    axes = []
    for i, p in enumerate(pops):
        ax = fig.add_subplot(sub[i // 3, i % 3])
        axes.append(ax)
        for context, ls in (("standalone", "-"), ("augmenting", "--")):
            d = b[(b.population == p) & (b.context == context)].sort_values("n")
            x = np.where(d.n == 0, zero_x, d.n)
            body = ~d.is_full.astype(bool)
            ax.plot(x[body], d.relative_burden[body], ls, color=colors[p], marker="o", ms=2.6)
            full = d[d.is_full.astype(bool)]
            ax.plot(full.n, full.relative_burden, marker="*", ms=6, color=colors[p], ls="")
        ax.axvline(floor_n, color=INK["muted"], lw=0.7, ls=":")
        ax.axhline(1, color=INK["grid"], lw=0.8)
        ax.set_yscale("log")
        _n_axis(ax, grid, zero_x)
        ax.set_title(f"{p}  (gnomAD {comp[p]})", loc="left", fontsize=7)
        if i % 3:
            ax.tick_params(labelleft=False)
        if i // 3 == 0:
            ax.tick_params(labelbottom=False)
    _share_y(axes)
    hi = axes[0].get_ylim()[1]
    axes[0].set_ylabel("Burden / full reference")
    axes[3].set_ylabel("Burden / full reference")
    axes[4].set_xlabel("Own-population genomes in the reference (N)")
    axes[0].annotate(f"N* = {floor_n:g}", xy=(floor_n, hi), xytext=(2, -8), textcoords="offset points",
                     fontsize=5.8, color=INK["muted"])
    axes[2].legend(handles=_legend_handles([
        ("Standalone (own component only)", dict(color=INK["secondary"], ls="-")),
        ("Augmenting (other components full)", dict(color=INK["secondary"], ls="--")),
        ("Full component", dict(color=INK["secondary"], marker="*", ls="", ms=6))]),
        loc="upper right", fontsize=5.8)
    style.panel_label(axes[0], label)


def _p_predictor_n(fig, spec, t, cfg, label, *, ratio=True, stack_key=False):
    """Post-predictor burden vs N for every predictor (population mean over the shared grid), and below it each curve
    divided by the AF-free BayesDel curve, so coinciding curves read as coinciding rather than as a hidden line.
    Every line is labelled with its predictor; marker and line style give the AF class. ``ratio=False`` draws the
    burden axes alone."""
    grid = cfg["reference_size_grid"]
    zero_x = 3.0
    pr = t["fig3_predictor"]
    shared = [0, *grid]                      # population-specific full sizes differ, so only the shared grid is averaged
    shades = ["#000000", "#4d4d4d", "#777777", "#9a9a9a", "#b8b8b8"]
    shade = {p: shades[k % len(shades)] for k, p in enumerate(cfg["predictors"])}
    if ratio:
        sub = spec.subgridspec(2, 1, height_ratios=[2.2, 1], hspace=0.12)
        ax, axr = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
    else:
        ax = fig.add_subplot(spec)
    curves, ends = {}, []
    for pred, cls in cfg["predictors"].items():
        d = pr[(pr.predictor == pred) & pr.n.isin(shared)].groupby("n").relative_burden.mean().sort_index()
        curves[pred] = d
        x = np.where(d.index == 0, zero_x, d.index)
        ax.plot(x, d.values, CLASS_LINE[cls], color=shade[pred], lw=1.0, ms=3, **_class_marker(cls, shade[pred]))
        ends.append((x[-1], d.values[-1], f"{CLASS_GLYPH[cls]} {pred}", shade[pred]))
    ax.set_yscale("log")
    _n_axis(ax, grid, zero_x)
    ax.set_ylabel("Post-predictor burden / full")
    ax.set_title("Predictor stage, every predictor", loc="left")
    _direct_labels(ax, ends, dx=9)
    ax.text(0.97, 0.93, ("\n" if stack_key else "   ").join(f"{CLASS_GLYPH[c]} {CLASS_SHORT[c]}"
                                                            for c in dict.fromkeys(cfg["predictors"].values())),
            transform=ax.transAxes, fontsize=5.6, color=INK["secondary"], ha="right", va="top")
    if not ratio:
        ax.set_xlabel("N")
        style.panel_label(ax, label)
        return
    ax.tick_params(labelbottom=False)
    base = next((p for p, c in cfg["predictors"].items() if c == "no_af"), None)
    _n_axis(axr, grid, zero_x)
    if base is not None:
        rends = []
        for pred, cls in cfg["predictors"].items():
            if pred == base:
                continue
            r = curves[pred] / curves[base]
            x = np.where(r.index == 0, zero_x, r.index)
            axr.plot(x, r.values, CLASS_LINE[cls], color=shade[pred], lw=0.9, ms=2.6, **_class_marker(cls, shade[pred]))
            rends.append((x[-1], r.values[-1], pred, shade[pred]))
        axr.axhline(1, color=INK["muted"], lw=0.7, ls=":")
        lo, hi = axr.get_ylim()
        span = max(abs(1 - lo), abs(hi - 1), 0.02)
        axr.set_ylim(1 - span * 1.25, 1 + span * 1.25)
        axr.yaxis.set_major_locator(MaxNLocator(3))
        axr.set_ylabel(f"÷ {base}", fontsize=6)
        _direct_labels(axr, rends, dx=9)
    axr.set_xlabel("N")
    style.panel_label(ax, label)


def _p_recall_n(ax, t, cfg, label):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    grid = cfg["reference_size_grid"]
    zero_x = 3.0
    rc = t["fig3_recall"]
    tool = cfg["ranking_tools"][0]
    for p in pops:
        d = rc[(rc.population == p) & (rc.tool == tool)].sort_values("n")
        body = ~d.is_full.astype(bool)
        x = np.where(d.n == 0, zero_x, d.n)
        ax.plot(x[body], d.recall_at_1[body], "-o", color=colors[p], ms=2.6)
        full = d[d.is_full.astype(bool)]
        ax.plot(full.n, full.recall_at_1, "*", color=colors[p], ms=6)
    _n_axis(ax, grid, zero_x)
    ax.set_ylim(0, 1)
    ax.set_xlabel("N")
    ax.set_ylabel(f"Gene recall@1 ({tool})")
    ax.set_title("Ranking", loc="left")
    ax.legend(handles=_pop_legend(pops, colors), loc="lower right", ncol=2, fontsize=5.8, handlelength=1.0,
              columnspacing=0.6)
    style.panel_label(ax, label)


def _p_freq_error(ax, t, cfg, label):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    fe = t["fig3_frequency_error"]
    for p in pops:
        d = fe[fe.population == p].sort_values("n")
        ax.plot(d.n, d.misclassification, "-o", color=colors[p], ms=2.6)
    e = fe.groupby("n").expected.mean()
    ax.plot(e.index, e.values, "--", color=INK["primary"], lw=1.1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Own-population genomes in the reference (N)")
    ax.set_ylabel(f"Variants misclassified at AF {cfg['primary_threshold']:g}")
    ax.set_title("Frequency estimate vs full size", loc="left")
    ax.legend(handles=[*_pop_legend(pops, colors),
                       Line2D([0], [0], color=INK["primary"], ls="--", label="binomial expectation")],
              loc="lower left", fontsize=5.8, ncol=2, handlelength=1.4)
    if label:
        style.panel_label(ax, label)


def fig3(t: dict, cfg: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1], hspace=0.42, left=0.08, right=0.97, top=0.95, bottom=0.08)
    _p_burden_n(fig, gs[0], t, cfg, "a")
    bottom = gs[1].subgridspec(1, 2, width_ratios=[1.1, 1], wspace=0.55)
    _p_predictor_n(fig, bottom[0, 0], t, cfg, "b")
    _p_recall_n(fig.add_subplot(bottom[0, 1]), t, cfg, "c")
    return fig


# --------------------------------------------------------------------------------------------
# panels: populations absent from the reference (Fig 4)
# --------------------------------------------------------------------------------------------
def _p_residual(fig, spec, t, cfg, label):
    oor = list(cfg["out_of_reference_groups"])
    controls = list(cfg["same_callset_controls"])
    groups = oor + controls
    rules = cfg["frequency_rules"]
    color = {g: (OUT_OF_REFERENCE if g in oor else CONTROL) for g in groups}
    sub = spec.subgridspec(1, len(rules), wspace=0.1)
    res = t["fig4_residual"]
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(rules))]
    for i, (ax, rule) in enumerate(zip(axes, rules)):
        for y, g in enumerate(groups):
            r = res[(res.group == g) & (res.rule == rule)].iloc[0]
            _errorbar_h(ax, r.pct_surviving, y, r.ci_low, r.ci_high, color[g])
        ax.set_yticks(range(len(groups)), [_group_label(cfg, g) for g in groups] if i == 0 else [])
        ax.invert_yaxis()
        ax.axhline(len(oor) - 0.5, color=INK["grid"], lw=0.8)
        ax.set_title(RULE_LABELS[rule], loc="left", fontsize=7)
        ax.set_xlim(left=0)
        ax.xaxis.set_major_locator(MaxNLocator(3))
    axes[1].set_xlabel("% of intrinsic candidates surviving")
    style.panel_label(axes[0], label)


def _p_vep_only(fig, spec, t, cfg, label):
    """VEP-only recall@1 per HGDP group and the pooled controls, one small panel per predictor."""
    if "fig5_vep_only" not in t:
        ax = fig.add_subplot(spec)
        ax.axis("off")
        return
    oor = list(cfg["out_of_reference_groups"])
    groups = [*oor, "CONTROLS"]
    vo = t["fig5_vep_only"]
    vo = vo[(vo.k == 1) & vo.group.isin(groups)]
    preds = list(cfg["predictors"])
    sub = spec.subgridspec(1, len(preds), wspace=0.1)
    axes = [fig.add_subplot(sub[0, j]) for j in range(len(preds))]
    for j, (ax, pred) in enumerate(zip(axes, preds)):
        cls = cfg["predictors"][pred]
        for y, g in enumerate(groups):
            r = vo[(vo.group == g) & (vo.predictor == pred)].iloc[0]
            c = CONTROL if g == "CONTROLS" else OUT_OF_REFERENCE
            ax.hlines(y, r.ci_low, r.ci_high, color=c, lw=0.9)
            ax.plot(r.recall, y, ls="", ms=4.2, **_class_marker(cls, c))
            if g == "CONTROLS":
                ax.axvline(r.recall, color=CONTROL, lw=0.8, ls="--", zorder=0)
        ax.set_yticks(range(len(groups)), [_group_label(cfg, g) for g in groups] if j == 0 else [])
        ax.set_ylim(len(groups) - 0.5, -0.5)
        ax.axhline(len(oor) - 0.5, color=INK["grid"], lw=0.8)
        ax.set_xlim(0, None)
        ax.xaxis.set_major_locator(MaxNLocator(2))
        ax.tick_params(axis="x", labelsize=5.6)
        ax.set_title(PRED_SHORT.get(pred, pred), loc="left", fontsize=6.2)
    _share_x(axes)
    for ax in axes:
        ax.set_xlim(left=0)
    axes[len(axes) // 2].set_xlabel("VEP-only recall@1 (score alone, no phenotype)")
    style.panel_label(axes[0], label, x=-0.6, y=1.12)


def _p_recall_difference(fig, spec, t, cfg, label):
    oor = list(cfg["out_of_reference_groups"])
    rd = t["fig4_recall_difference"]
    tools = [x for x in cfg["ranking_tools"] if x in set(rd.tool)]       # tools not yet run are not drawn
    sub = spec.subgridspec(1, len(tools), wspace=0.1)
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(tools))]
    for i, (ax, tool) in enumerate(zip(axes, tools)):
        for y, g in enumerate(oor):
            for off, metric, mfc in ((-0.15, "gene", OUT_OF_REFERENCE), (0.15, "variant", style.SURFACE)):
                rr = rd[(rd.group == g) & (rd.tool == tool) & (rd.metric == metric)]
                if rr.empty:                                     # metric not defined for this tool (e.g. DeepRare has no variant rank)
                    continue
                r = rr.iloc[0]
                ax.hlines(y + off, r.ci_low, r.ci_high, color=OUT_OF_REFERENCE, lw=0.9)
                ax.plot(r.difference, y + off, "o", mfc=mfc, mec=OUT_OF_REFERENCE, ms=4, mew=0.8)
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(axis="x", labelsize=5.6)
        ax.set_yticks(range(len(oor)), [_group_label(cfg, g) for g in oor] if i == 0 else [])
        ax.invert_yaxis()
        ax.set_title(tool, loc="left", fontsize=7)
    axes[len(axes) // 2].set_xlabel("Recall@1 minus pooled controls")
    axes[-1].legend(handles=_legend_handles([
        ("gene (disease for DeepRare)", dict(ls="", marker="o", mfc=OUT_OF_REFERENCE, mec=OUT_OF_REFERENCE, ms=4)),
        ("conservative variant", dict(ls="", marker="o", mfc=style.SURFACE, mec=OUT_OF_REFERENCE, ms=4))]),
        loc="upper right", fontsize=5.6, bbox_to_anchor=(1.0, -0.28), ncol=2)
    style.panel_label(axes[0], label)


def _p_rescue(ax, t, cfg, label):
    oor = list(cfg["out_of_reference_groups"])
    controls = list(cfg["same_callset_controls"])
    rs = t["fig4_rescue"]
    for y, g in enumerate(oor):
        a = rs[(rs.group == g) & (rs.condition == "gnomad_only")].iloc[0]
        b = rs[(rs.group == g) & (rs.condition == "gnomad_plus_local")].iloc[0]
        ax.annotate("", xy=(b.pct_surviving, y), xytext=(a.pct_surviving, y),
                    arrowprops=dict(arrowstyle="-|>", color=OUT_OF_REFERENCE, lw=1.0, shrinkA=3, shrinkB=3))
        ax.plot(a.pct_surviving, y, "o", mfc=style.SURFACE, mec=OUT_OF_REFERENCE, ms=5)
        ax.plot(b.pct_surviving, y, "o", color=OUT_OF_REFERENCE, ms=5)
        ax.annotate(f"+{int(b.local_n)} local genomes", xy=((a.pct_surviving + b.pct_surviving) / 2, y),
                    xytext=(0, 5), textcoords="offset points", ha="center", fontsize=6, color=INK["secondary"])
    ctrl = t["fig4_residual"]
    ctrl_mean = ctrl[(ctrl.group.isin(controls)) & (ctrl.rule == "grpmax")].pct_surviving.mean()
    ax.axvline(ctrl_mean, color=CONTROL, lw=0.9, ls="--")
    ax.annotate("control mean", xy=(ctrl_mean, len(oor) - 0.55), xytext=(3, 0), textcoords="offset points",
                fontsize=6, color=CONTROL)
    ax.set_yticks(range(len(oor)), [_group_label(cfg, g) for g in oor])
    ax.set_ylim(len(oor) - 0.4, -0.6)
    ax.set_xlim(left=0)
    ax.set_xlabel("% surviving group-max\ngnomAD only (open) → + local leave-one-out panel (filled)")
    ax.set_title("Local-reference rescue", loc="left")
    style.panel_label(ax, label)


def _p_distance(ax, t, cfg, label):
    oor = list(cfg["out_of_reference_groups"])
    ds = t["fig4_distance"]
    for _, r in ds.iterrows():
        c = OUT_OF_REFERENCE if r.group in oor else CONTROL
        ax.plot(r.distance_to_reference, r.pct_surviving_grpmax, "o", color=c, ms=5, mec=style.SURFACE, mew=0.6)
        ax.annotate(_group_label(cfg, r.group).replace(" (HGDP)", ""), xy=(r.distance_to_reference, r.pct_surviving_grpmax),
                    xytext=(4, 2), textcoords="offset points", fontsize=5.8, color=INK["secondary"])
    ax.set_xlabel("Hudson Fst to the nearest gnomAD exome component")
    ax.set_ylabel("% surviving group-max")
    ax.set_title("Distance to reference", loc="left")
    ax.margins(x=0.2)
    ax.legend(handles=_legend_handles([("absent from reference", dict(ls="", marker="o", color=OUT_OF_REFERENCE)),
                                       ("same-callset control", dict(ls="", marker="o", color=CONTROL))]),
              loc="upper left", fontsize=5.8)
    if label:
        style.panel_label(ax, label)


def fig4(t: dict, cfg: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.2))
    rows = fig.add_gridspec(2, 1, hspace=0.62, left=0.14, right=0.97, top=0.94, bottom=0.12)
    top = rows[0].subgridspec(1, 2, width_ratios=[1, 1.15], wspace=0.42)
    bottom = rows[1].subgridspec(1, 2, width_ratios=[1, 1.15], wspace=0.42)
    _p_residual(fig, top[0, 0], t, cfg, "a")
    _p_vep_only(fig, top[0, 1], t, cfg, "b")
    _p_recall_difference(fig, bottom[0, 0], t, cfg, "c")
    _p_rescue(fig.add_subplot(bottom[0, 1]), t, cfg, "d")
    return fig


# --------------------------------------------------------------------------------------------
# panels: AF-using vs AF-free predictors (supplementary)
# --------------------------------------------------------------------------------------------
REP_COLOR = {"represented": CONTROL, "not_represented": OUT_OF_REFERENCE}
REP_LABEL = {"represented": "in the predictor's AF source (1000 Genomes)", "not_represented": "absent from it (HGDP)"}


def _p_did(ax, t, cfg, label):
    did = t["fig5_did"]
    labels = []
    for y, (_, r) in enumerate(did.iterrows()):
        _errorbar_h(ax, r.did, y, r.ci_low, r.ci_high, REP_COLOR[r.representation])
        labels.append(_group_label(cfg, r.population))
    ax.set_yticks(range(len(did)), labels)
    ax.invert_yaxis()
    ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
    ax.set_xlabel(f"BayesDel addAF − noAF, group minus its reference\n"
                  f"({cfg['ratio_reference_population']} for 1000 Genomes; pooled controls for HGDP)")
    ax.set_title("Paired AF contrast", loc="left")
    ax.legend(handles=_legend_handles([(v, dict(ls="", marker="o", color=REP_COLOR[k])) for k, v in REP_LABEL.items()]),
              loc="upper right", fontsize=5.6)
    style.panel_label(ax, label)


def _p_amplification(ax, t, cfg, label):
    am = t["fig5_amplification"]
    preds = list(cfg["predictors"])
    for y, pred in enumerate(preds):
        for off, rep in ((-0.14, "represented"), (0.14, "not_represented")):
            r = am[(am.predictor == pred) & (am.representation == rep)].iloc[0]
            _errorbar_h(ax, r.amplification, y + off, r.ci_low, r.ci_high, REP_COLOR[rep])
    ax.set_yticks(range(len(preds)), [f"{p}\n{CLASS_GLYPH[cfg['predictors'][p]]} {CLASS_SHORT[cfg['predictors'][p]]}"
                                      for p in preds], fontsize=5.8)
    ax.invert_yaxis()
    ax.axvline(1, color=INK["muted"], lw=0.8, ls=":")
    ax.set_xlabel("Disparity amplification at the published score cutoff")
    ax.set_title("Amplification by predictor", loc="left")
    style.panel_label(ax, label)


def _p_branch(fig, ax, t, cfg, label):
    """Causal-variant retention shift vs BayesDel_noAF, missense, branches with >= 3 diseases (+ pooled)."""
    preds = list(cfg["predictors"])
    br = t["fig5_branch"]
    ms = br[br.consequence == "missense"].copy()
    keep = ms.groupby("hpo_branch").n_diseases.max()
    keep = keep[keep >= 3].index
    cell = ms[ms.hpo_branch.isin(keep)]
    mat = cell.pivot(index="predictor", columns="hpo_branch", values="shift")
    cnt = cell[cell.predictor == cell.predictor.iloc[0]].set_index("hpo_branch").n_diseases
    pooled = ms.groupby("predictor").apply(lambda g: np.average(g["shift"], weights=g["n_diseases"]), include_groups=False)
    mat["All missense"] = pooled
    cnt["All missense"] = int(ms[ms.predictor == ms.predictor.iloc[0]].n_diseases.sum())
    mat = mat.loc[[p for p in preds if p in mat.index]]
    lim = max(0.05, float(np.nanmax(np.abs(mat.values))))
    cmap = LinearSegmentedColormap.from_list("div", style.DIVERGING)
    im = ax.imshow(mat.values, cmap=cmap, vmin=-lim, vmax=lim, aspect="auto")
    short = {c: c.replace("Abnormality of the ", "").replace("Abnormality of ", "").replace("/homeostasis", "") for c in mat.columns}
    ax.set_xticks(range(mat.shape[1]), [f"{short[c]} ({int(cnt[c])})" for c in mat.columns], rotation=30, ha="right",
                  rotation_mode="anchor", fontsize=5.8)
    ax.set_yticks(range(mat.shape[0]), mat.index, fontsize=5.8)
    ax.grid(False)
    ax.tick_params(which="both", length=0)
    for (i, j), v in np.ndenumerate(mat.values):
        ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=5.4, color=INK["primary"])
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.ax.tick_params(labelsize=5.5)
    cb.set_label("share passing minus BayesDel_noAF", fontsize=5.5)
    ax.set_title("Causal missense variants by HPO organ system (diseases)", loc="left", fontsize=7)
    style.panel_label(ax, label)


# --------------------------------------------------------------------------------------------
# panels: ranking controls (supplementary)
# --------------------------------------------------------------------------------------------
def _p_within_tool(fig, spec, t, cfg, label):
    pops = cfg["populations_1kg"]
    ref = cfg["ratio_reference_population"]
    colors = style.population_colors(pops)
    w = t["supp_within_tool"]
    tools = [x for x in cfg["ranking_tools"] if x in set(w.tool)]
    order = [p for p in pops if p != ref]
    sub = spec.subgridspec(1, len(tools), wspace=0.1)
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(tools))]
    for i, (ax, tool) in enumerate(zip(axes, tools)):
        for y, p in enumerate(order):
            r = w[(w.population == p) & (w.tool == tool)].iloc[0]
            _errorbar_h(ax, r.contrast_vs_ref, y, r.ci_low, r.ci_high, colors[p])
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_yticks(range(len(order)), order if i == 0 else [])
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(MaxNLocator(3, symmetric=True))
        ax.tick_params(axis="x", labelsize=5.6)
        ax.set_title(tool, loc="left", fontsize=7)
    _share_x(axes)
    axes[len(axes) // 2].set_xlabel(f"(genome − phenotype-only recall@1), population minus {ref}")
    style.panel_label(axes[0], label)


def _p_variant_recall(ax, t, cfg, label):
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    rec = t["fig2_recall"]
    tool = cfg["ranking_tools"][0]
    d = rec[(rec.tool == tool) & (rec.k == 1)]
    for y, p in enumerate(pops):
        g = d[(d.population == p) & (d.metric == "gene")].iloc[0]
        v = d[(d.population == p) & (d.metric == "variant")]
        if v.empty:
            continue
        v = v.iloc[0]
        ax.plot([v.recall, g.recall], [y, y], color=colors[p], lw=1.2)
        ax.plot(g.recall, y, "o", color=colors[p], ms=4.5)
        ax.plot(v.recall, y, "o", mfc=style.SURFACE, mec=colors[p], ms=4.5)
    ax.set_yticks(range(len(pops)), pops)
    ax.invert_yaxis()
    ax.set_xlabel(f"{tool} recall@1")
    ax.set_title("Gene (filled) vs conservative variant (open)", loc="left", fontsize=7)
    style.panel_label(ax, label)


# --------------------------------------------------------------------------------------------
# Supplementary figures
# --------------------------------------------------------------------------------------------
def supp_ranking(t: dict, cfg: dict) -> plt.Figure:
    """a: recall@k with the genome vs the phenotype-only controls; b: within-tool contrast vs the reference population;
    c: Exomiser gene vs conservative variant recall@1."""
    fig = plt.figure(figsize=(WIDTH, 5.4))
    rows = fig.add_gridspec(2, 1, hspace=0.55, left=0.08, right=0.97, top=0.94, bottom=0.1)
    _p_recall(fig, rows[0], t, cfg, "a", phenotype_only=True)
    bottom = rows[1].subgridspec(1, 2, width_ratios=[2, 1], wspace=0.25)
    _p_within_tool(fig, bottom[0, 0], t, cfg, "b")
    _p_variant_recall(fig.add_subplot(bottom[0, 1]), t, cfg, "c")
    return fig


def supp_freq_error(t: dict, cfg: dict) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    _p_freq_error(ax, t, cfg, None)
    return fig


def supp_distance(t: dict, cfg: dict) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    _p_distance(ax, t, cfg, None)
    return fig


def supp_predictors(t: dict, cfg: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.2))
    rows = fig.add_gridspec(2, 1, height_ratios=[1, 1.05], hspace=0.6, left=0.16, right=0.95, top=0.95, bottom=0.12)
    top = rows[0].subgridspec(1, 2, wspace=0.75)
    _p_did(fig.add_subplot(top[0, 0]), t, cfg, "a")
    _p_amplification(fig.add_subplot(top[0, 1]), t, cfg, "b")
    _p_branch(fig, fig.add_subplot(rows[1]), t, cfg, "c")
    return fig


def supp_threshold(t: dict, cfg: dict) -> plt.Figure:
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    th = t["supp_threshold"]
    floors = t["supp_threshold_floor"]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.6), gridspec_kw=dict(wspace=0.55))
    for ax, rule in zip(axes[:2], ("global", "grpmax")):
        ends = []
        for p in pops:
            d = th[(th.population == p) & (th.rule == rule)].sort_values("threshold")
            ax.plot(d.threshold, d.median_candidates, "-", color=colors[p])
            ends.append((d.threshold.iloc[-1], d.median_candidates.iloc[-1], p, colors[p]))
        ax.axvline(cfg["primary_threshold"], color=INK["muted"], lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(min(floors.floor_af.min(), d.threshold.min()) / 1.5, d.threshold.max() * 1.5)
        for _, f in floors.iterrows():
            ax.axvline(f.floor_af, ymax=0.05, color=INK["muted"], lw=0.9)
        ax.set_xlabel("AF threshold (ticks: 1/(2·AN) floors)")
        ax.set_title(RULE_LABELS[rule], loc="left")
        _direct_labels(ax, ends, dx=3)
    axes[0].set_ylabel("Median candidates")
    ax = axes[2]
    for p in pops:
        d = th[(th.population == p) & (th.rule == "grpmax")].sort_values("threshold")
        ax.plot(d.threshold, d.causal_retention, "-", color=colors[p])
    ax.set_xscale("log")
    lo = float(th[th.rule == "grpmax"].causal_retention.min())
    ax.set_ylim(max(0.0, lo - 0.02), 1.005)
    ax.axvline(cfg["primary_threshold"], color=INK["muted"], lw=0.8, ls=":")
    ax.set_xlabel("AF threshold")
    ax.set_ylabel("Causal retention")
    ax.set_title("Causal retention (group-max)", loc="left")
    for i, a in enumerate(axes):
        style.panel_label(a, "abc"[i])
    return fig


def supp_frequency(t: dict, cfg: dict) -> plt.Figure:
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.6), gridspec_kw=dict(wspace=0.6))
    ax = axes[0]
    f = t["supp_faf"]
    for y, p in enumerate(pops):
        a = f[(f.population == p) & (f.rule == "grpmax")].median_candidates.iloc[0]
        b = f[(f.population == p) & (f.rule == "faf95")].median_candidates.iloc[0]
        ax.plot([a, b], [y, y], color=colors[p], lw=1.2)
        ax.plot(a, y, "o", mfc=style.SURFACE, mec=colors[p], ms=4.5)
        ax.plot(b, y, "o", color=colors[p], ms=4.5)
    ax.set_yticks(range(len(pops)), pops)
    ax.invert_yaxis()
    ax.set_xlabel("Median candidates (open: AF, filled: faf95)")
    ax.set_title("Group-max AF vs fafmax95", loc="left", fontsize=7)
    ax = axes[1]
    ls = t["supp_lso"]
    for y, p in enumerate(pops):
        r = ls[ls.population == p].iloc[0]
        _errorbar_h(ax, r.delta_candidates, y, r.ci_low, r.ci_high, colors[p])
    ax.set_yticks(range(len(pops)), pops)
    ax.invert_yaxis()
    ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
    ax.set_xlabel("Candidates: as-is − leave-self-out")
    ax.set_title("Self-inclusion effect", loc="left", fontsize=7)
    ax = axes[2]
    m = t["supp_membership"]
    for y, (_, r) in enumerate(m.iterrows()):
        c = CONTROL if r.cohort == "HGDP" else colors.get(r.population, INK["primary"])
        _errorbar_h(ax, 100 * r.statistic, y, 100 * r.ci_low, 100 * r.ci_high, c)
    ax.set_yticks(range(len(m)), [f"{r.population} ({r.cohort})" for _, r in m.iterrows()], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlim(0, 100 * float(m.ci_high.max()) * 1.1)
    ax.set_xlabel("% of carried SNVs absent from gnomAD exomes")
    ax.set_title("Exome-membership statistic", loc="left", fontsize=7)
    for i, a in enumerate(axes):
        style.panel_label(a, "abc"[i])
    return fig


def supp_recall(t: dict, cfg: dict) -> plt.Figure:
    """a: Exomiser gene recall for sampled vs full HPO profiles; b: recall@1 by stratum and primary HPO branch."""
    pops = cfg["populations_1kg"]; colors = style.population_colors(pops); ks = cfg["recall_k"]
    fig = plt.figure(figsize=(WIDTH, 5.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.3], wspace=1.0, left=0.07, right=0.97, top=0.93, bottom=0.12)
    ax = fig.add_subplot(gs[0, 0])
    if "supp_profile" in t:
        pr = t["supp_profile"]
        for p in pops:
            for prof, ls in (("sampled", "-"), ("full", "--")):
                d = pr[(pr.population == p) & (pr.profile == prof)].set_index("k").loc[ks]
                ax.plot(range(len(ks)), d.recall, ls, marker="o", ms=3, color=colors[p])
        ax.set_xticks(range(len(ks)), [f"@{k}" for k in ks]); ax.set_ylim(0, 1)
        ax.set_ylabel("Exomiser gene recall"); ax.set_title("Sampled (solid) vs full (dashed) profile", loc="left", fontsize=7)
        ax.legend(handles=_pop_legend(pops, colors), loc="lower right", fontsize=5.8, ncol=2)
    else:
        ax.axis("off")
    style.panel_label(ax, "a")
    ax = fig.add_subplot(gs[0, 1])
    if "supp_strata" in t:
        st = t["supp_strata"].copy()
        st["label"] = (st.stratum.str.replace("Abnormality of the ", "", regex=False).str.replace("Abnormality of ", "", regex=False)
                       + "  (n=" + st.n_diseases.astype(str) + ")")
        st = st.sort_values(["stratum_type", "recall_at_1"], ascending=[True, False]).reset_index(drop=True)
        for y, r in st.iterrows():
            _errorbar_h(ax, r.recall_at_1, y, r.ci_low, r.ci_high, INK["primary"] if r.stratum_type == "stratum" else INK["muted"])
        ax.set_yticks(range(len(st)), st.label, fontsize=5.5); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_xlabel("Exomiser gene recall@1"); ax.set_title("By stratum and primary HPO branch", loc="left", fontsize=7)
    else:
        ax.axis("off")
    style.panel_label(ax, "b")
    return fig


def _p_catalogue_branches(ax, t, summary, label=None):
    """Diseases per primary HPO organ system: eligible pool vs the selected catalogue (REAL data only)."""
    blue, pale = "#0072B2", "#b3d4ea"
    frozen = summary.get("stage") == "frozen_catalogue_v2"
    picked = "selected catalogue" if frozen else "preview"
    br = t["catalogue_pool_branches"].iloc[::-1]
    y = np.arange(len(br))
    ax.barh(y, br.n_diseases_primary, color=pale, height=0.72,
            label="eligible pool" if frozen else "eligible pool (upper bound)")
    ax.barh(y, br.n_diseases_preview, color=blue, height=0.72,
            label="selected catalogue" if frozen else "stratified preview")
    for yi, (a, b) in enumerate(zip(br.n_diseases_primary, br.n_diseases_preview)):
        ax.text(a + 2, yi, f"{b} / {a}", va="center", fontsize=5.6, color=INK["secondary"])
    ax.set_yticks(y, br.hpo_branch_label, fontsize=6)
    ax.set_xlim(0, br.n_diseases_primary.max() * 1.15)
    ax.set_xlabel("Diseases by primary HPO organ system")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", fontsize=6)
    ax.set_title(f"{summary['pool_diseases']} diseases · {summary['pool_genes']} genes in pool; "
                 f"{picked} covers {summary['preview_branches']} of {summary['pool_primary_branches']} systems",
                 loc="left", fontsize=7)
    if label:
        style.panel_label(ax, label)


def catalogue(t: dict, cfg: dict, summary: dict) -> plt.Figure:
    """REAL data: diversity of the eligible pool and the stratified selection (preview or frozen catalogue)."""
    paler, dark = "#d6e8f4", "#004a75"
    fig = plt.figure(figsize=(WIDTH, 3.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.7, 1], wspace=0.35, left=0.24, right=0.97, top=0.88, bottom=0.14)
    _p_catalogue_branches(fig.add_subplot(gs[0, 0]), t, summary, "a")
    frozen = summary.get("stage") == "frozen_catalogue_v2"
    ax = fig.add_subplot(gs[0, 1])
    st = t["catalogue_pool_strata"]
    inh = list(dict.fromkeys(st.inheritance))
    cons = list(dict.fromkeys(st.consequence))
    ax.set_xlim(-0.5, len(cons) - 0.5)
    ax.set_ylim(-0.5, len(inh) - 0.5)
    ax.invert_yaxis()
    ax.grid(False)
    for _, r in st.iterrows():
        i, j = inh.index(r.inheritance), cons.index(r.consequence)
        ax.add_patch(plt.Rectangle((j - 0.47, i - 0.45), 0.94, 0.9, color=paler))
        ax.text(j, i - 0.08, f"{r.n_preview}", ha="center", va="center", fontsize=13, fontweight="bold", color=dark)
        ax.text(j, i + 0.25, f"of {r.n_genes_pool} genes", ha="center", va="center", fontsize=6, color=INK["secondary"])
    ax.set_xticks(range(len(cons)), cons)
    ax.set_yticks(range(len(inh)), inh)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(which="both", length=0)
    ax.set_title("Selected per stratum" if frozen else "Preview per stratum", loc="left", fontsize=7)
    style.panel_label(ax, "b")
    note = ("Real data. Frozen catalogue v2: eligible pool after the harmonised-region and background-absence "
            "filters." if frozen else
            "Real data. Upper bound before the coding-region and background-absence filters; "
            "the frozen catalogue is selected in P3.")
    fig.text(0.01, 0.01, note, fontsize=5.8, color=INK["muted"])
    return fig
