"""Figure panels for iteration 4 (docs/iteration4/plan.md, Stage G). Every function reads contract-validated tables only.

Panels kept from iteration 3 are drawn by ``panels._p_*``; new panels live here. Where a table has several analysis sets the
pre-registered union (catalogue v2 + v3) is drawn when present, otherwise catalogue v2, and the panel title names the set.
Nothing here types a result number: plotted values and the few printed estimates come from the tables.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from equip_rd.figures import panels as P
from equip_rd.figures import style
from equip_rd.figures.style import CONTROL, INK, OUT_OF_REFERENCE

WIDTH = P.WIDTH
SET_LABEL = {"union": "300 diseases", "v2": "100 diseases (v2)", "v3": "200 diseases (v3)"}
PANEL_LABEL = {"gnomad_only": "gnomAD only", "pruned": "+ unrelated local panel", "matched": "matched N"}
LOCAL_RULE_LABEL = {"point_af": "point AF", "faf95": "faf95"}
TOOL_METRIC = {"Exomiser": "gene", "LIRICAL": "gene", "DeepRare": "disease_strict"}


def _pick(df: pd.DataFrame, prefer=("union", "v2")) -> tuple[pd.DataFrame, str]:
    """Rows of the first analysis set present (union, else v2)."""
    if "analysis_set" not in df:
        return df, ""
    for s in prefer:
        if (df.analysis_set == s).any():
            return df[df.analysis_set == s], s
    return df.iloc[0:0], ""


def _groups(cfg, cfg4, *, exploratory=True, controls=True):
    g = list(cfg["out_of_reference_groups"])
    if exploratory:
        g += list(cfg4["out_of_reference_groups_added"])
    if controls:
        g += list(cfg["same_callset_controls"])
    return g


def _label(cfg, cfg4, g):
    extra = {k: v for k, v in cfg4["out_of_reference_groups_added"].items()}
    if g in extra:
        return f"{extra[g]['label']} (exploratory)"
    return P._group_label(cfg, g)


SHORT = {"OCE": "Oceanian", "BIA": "Biaka", "MBU": "Mbuti", "AMZ": "Amazonian", "HYRI": "Yoruba",
         "HAN": "Han", "FRA": "French"}


def _short(g):
    return SHORT.get(g, g)


def _gcolor(cfg, g):
    return CONTROL if g in cfg["same_callset_controls"] else OUT_OF_REFERENCE


def _gmfc(cfg, cfg4, g):
    """Filled marker; an exploratory group open."""
    return style.SURFACE if g in cfg4["out_of_reference_groups_added"] else _gcolor(cfg, g)


# --------------------------------------------------------------------------------------------
# Fig 2 — the pipeline in 1000 Genomes populations
# --------------------------------------------------------------------------------------------
def _p_predictor_domain(fig, spec, t, cfg, label):
    """Change in log2 disparity across each predictor's cutoff, within the predictor's domain (filled/class marker), with the
    two pipeline bounds (out-of-domain kept: open square; removed: x)."""
    pops = cfg["populations_1kg"]
    ref = cfg["ratio_reference_population"]
    colors = style.population_colors(pops)
    sh = t["it4_predictor_shift"]
    sh = sh[sh.rule == "grpmax"]
    order = [p for p in pops if p != ref]
    preds = list(cfg["predictors"])
    sub = spec.subgridspec(1, len(preds), wspace=0.1)
    axes = [fig.add_subplot(sub[0, j]) for j in range(len(preds))]
    for j, (ax, pred) in enumerate(zip(axes, preds)):
        cls = cfg["predictors"][pred]
        for yi, p in enumerate(order):
            d = sh[(sh.population == p) & (sh.predictor == pred)].set_index("domain")
            r = d.loc["within_domain"]
            ax.hlines(yi, r.ci_low, r.ci_high, color=colors[p], lw=0.9)
            ax.plot(r.delta_log2_ratio, yi, ls="", ms=4.2, **P._class_marker(cls, colors[p]))
            for dom, mk in (("out_of_domain_retained", "s"), ("out_of_domain_removed", "x")):
                if dom in d.index:
                    ax.plot(d.loc[dom].delta_log2_ratio, yi + 0.28, mk, ms=2.6, mfc="none", mec=INK["muted"],
                            color=INK["muted"], mew=0.6)
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_yticks(range(len(order)), order if j == 0 else [])
        ax.set_ylim(len(order) - 0.3, -0.5)
        ax.xaxis.set_major_locator(MaxNLocator(3, symmetric=True))
        ax.tick_params(axis="x", labelsize=5.6)
        share = sh[(sh.predictor == pred) & (sh.domain == "within_domain")].in_domain_share.mean()
        ax.set_title(pred, loc="left", fontsize=6.2, pad=9)
        ax.text(0, 1.015, f"{P.CLASS_GLYPH[cls]} {P.CLASS_SHORT[cls]} · {100 * share:.0f}% in domain", transform=ax.transAxes,
                fontsize=5.3, color=INK["secondary"], va="bottom")
    P._share_x(axes)
    axes[len(axes) // 2].set_xlabel(f"Change in log2 disparity vs {ref} across the cutoff, within the predictor's domain")
    axes[-1].legend(handles=P._legend_handles([
        ("bound: out-of-domain kept", dict(ls="", marker="s", ms=2.6, mfc="none", mec=INK["muted"])),
        ("bound: out-of-domain removed", dict(ls="", marker="x", ms=2.6, color=INK["muted"]))]),
        loc="lower right", bbox_to_anchor=(1.0, 1.16), ncol=2, fontsize=5.6)
    style.panel_label(axes[0], label, x=-0.55, y=1.1)


def _p_recall_rule(fig, spec, t, cfg, label):
    """Recall@1 by frequency rule and tool, 1000 Genomes populations (leave-self-out)."""
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    rules = cfg["frequency_rules"]
    rr = t["it4_recall_by_rule"]
    rr = rr[(rr.cohort == "1KG") & (rr.k == 1)]
    tools = [x for x in cfg["ranking_tools"] if x in set(rr.tool)]
    sub = spec.subgridspec(1, len(tools), wspace=0.08, width_ratios=[3 if x != "DeepRare" else 1.3 for x in tools])
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(tools))]
    for i, (ax, tool) in enumerate(zip(axes, tools)):
        d0, aset = _pick(rr[(rr.tool == tool) & (rr.metric == TOOL_METRIC[tool])])
        rl = [r for r in rules if r in set(d0.rule)]
        for j, p in enumerate(pops):
            d = d0[d0.group == p].set_index("rule").reindex(rl)
            x = np.arange(len(rl)) + (j - (len(pops) - 1) / 2) * 0.06
            ax.plot(x, d.recall, "-o" if len(rl) > 1 else "o", color=colors[p], ms=2.8, lw=0.9)
            ax.vlines(x, d.ci_low, d.ci_high, color=colors[p], lw=0.6, alpha=0.7)
        ax.set_xticks(range(len(rl)), [P.RULE_LABELS[r].replace(" AF", "") for r in rl], fontsize=5.8)
        ax.set_xlim(-0.5, len(rl) - 0.5)
        ax.set_title(f"{tool}\n{SET_LABEL.get(aset, aset)}", loc="left", fontsize=6.2)
        if i:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Recall@1 (gene; disease for DeepRare)")
    P._share_y(axes)
    lax = axes[1] if len(axes) > 1 else axes[0]
    lax.legend(handles=P._pop_legend(pops, colors), loc="lower center", ncol=3, fontsize=5.2, handlelength=0.8,
               columnspacing=0.5)
    style.panel_label(axes[0], label)


def _p_burden_curve(ax, t, cfg, label):
    """Observed recall@1 against candidate count (all Exomiser arms), and the model's population terms given burden."""
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    cv, aset = _pick(t["it4_burden_recall_curve"])
    oor = list(cfg["out_of_reference_groups"])
    for p in pops:
        d = cv[(cv.cohort == "1KG") & (cv.group == p) & (cv.n_runs >= 200)].sort_values("log2_candidates")
        ax.plot(2 ** d.log2_candidates, d.recall, "-o", color=colors[p], ms=2.4, lw=0.9)
    h = cv[(cv.cohort == "HGDP") & cv.group.isin(oor) & (cv.n_runs >= 200)]
    h = h.groupby("log2_candidates").apply(lambda x: np.average(x.recall, weights=x.n_runs), include_groups=False)
    ax.plot(2 ** h.index, h.values, "--", color=OUT_OF_REFERENCE, lw=1.1, label="absent from reference (HGDP)")
    ax.set_xscale("log", base=2)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Candidates entering the ranker (bins of one doubling)")
    ax.set_ylabel("Exomiser gene recall@1")
    m, _ = _pick(t["it4_burden_recall_model"])
    b = m[(m.model == "adjusted") & (m.term == "log2_candidates")]
    if not b.empty:
        b = b.iloc[0]
        ax.text(0.03, 0.05, f"log-odds per doubling {b.estimate:.2f} [{b.ci_low:.2f}, {b.ci_high:.2f}]",
                transform=ax.transAxes, fontsize=5.6, color=INK["secondary"])
    ax.set_title(f"Burden and recall, {SET_LABEL.get(aset, aset)}", loc="left", fontsize=7)
    ax.legend(handles=[*P._pop_legend(pops, colors), Line2D([0], [0], color=OUT_OF_REFERENCE, ls="--", label="HGDP absent")],
              loc="lower left", bbox_to_anchor=(0.0, 0.1), ncol=2, fontsize=5.2, handlelength=1.0, columnspacing=0.6)
    style.panel_label(ax, label)


def it4_fig2(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 8.6))
    rows = fig.add_gridspec(3, 1, hspace=0.75, left=0.08, right=0.97, top=0.96, bottom=0.07, height_ratios=[1, 0.9, 1])
    top = rows[0].subgridspec(1, 2, width_ratios=[1, 1.45], wspace=0.32)
    P._p_funnel(fig.add_subplot(top[0, 0]), t, cfg, "a")
    P._p_disparity(fig, top[0, 1], t, cfg, "b")
    _p_predictor_domain(fig, rows[1], t, cfg, "c")
    bottom = rows[2].subgridspec(1, 2, width_ratios=[1.35, 1], wspace=0.25)
    _p_recall_rule(fig, bottom[0, 0], t, cfg, "d")
    _p_burden_curve(fig.add_subplot(bottom[0, 1]), t, cfg, "e")
    return fig


# --------------------------------------------------------------------------------------------
# Fig 3 — reference size and threshold
# --------------------------------------------------------------------------------------------
def _p_burden_nstar(fig, spec, t, cfg, label):
    """Burden relative to the full reference against N/N*, N* = 1/(2t), standalone reference, one panel per threshold."""
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    b = t["it4_fig3_burden"]
    b = b[(b.context == "standalone") & (b.n > 0) & ~b.is_full.astype(bool)]
    ths = sorted(b.threshold.unique())
    sub = spec.subgridspec(1, len(ths), wspace=0.1)
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(ths))]
    for i, (ax, th) in enumerate(zip(axes, ths)):
        for p in pops:
            d = b[(b.population == p) & (b.threshold == th)].sort_values("n")
            ax.plot(d.n_over_nstar, d.relative_burden, "-o", color=colors[p], ms=2.4, lw=0.9)
        for x in (1, 2):
            ax.axvline(x, color=INK["muted"], lw=0.7, ls=":")
        ax.axhline(1, color=INK["grid"], lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_yticks([1, 2, 4, 8], ["1", "2", "4", "8"])
        ax.yaxis.set_minor_locator(plt.NullLocator())
        ax.set_title(f"t = {th:g}  (N* = {1 / (2 * th):g})", loc="left", fontsize=6.5)
        if i:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Burden / full reference")
    P._share_y(axes)
    P._share_x(axes)
    axes[len(axes) // 2].set_xlabel("Own-population genomes in the reference, N / N*")
    axes[-1].legend(handles=P._pop_legend(pops, colors), loc="upper right", ncol=2, fontsize=5.4, handlelength=0.8)
    style.panel_label(axes[0], label)


def _p_threshold_recall(fig, spec, t, cfg, label):
    """Exomiser gene recall@1 across the frequency threshold (5 backgrounds per population), and causal-allele retention."""
    pops = cfg["populations_1kg"]
    colors = style.population_colors(pops)
    tr = t["it4_threshold_recall"]
    tr = tr[tr.k == 1]
    rules = [r for r in cfg["frequency_rules"] if r in set(tr.rule)]
    sub = spec.subgridspec(2, len(rules), height_ratios=[2.4, 1], hspace=0.1, wspace=0.1)
    axes, raxes = [], []
    for i, rule in enumerate(rules):
        ax, axr = fig.add_subplot(sub[0, i]), fig.add_subplot(sub[1, i])
        axes.append(ax); raxes.append(axr)
        for p in pops:
            d = tr[(tr.rule == rule) & (tr.population == p)].sort_values("threshold")
            ax.plot(d.threshold, d.recall, "-o", color=colors[p], ms=2.2, lw=0.9)
        d = tr[tr.rule == rule].groupby("threshold").causal_retained.mean()
        axr.plot(d.index, d.values, "-", color=INK["primary"], lw=1.0)
        for a in (ax, axr):
            a.set_xscale("log")
            a.axvline(cfg["primary_threshold"], color=INK["muted"], lw=0.7, ls=":")
        ax.set_title(P.RULE_LABELS[rule], loc="left", fontsize=6.5)
        ax.tick_params(labelbottom=False)
        axr.set_ylim(0.8, 1.01)
        axr.yaxis.set_major_locator(MaxNLocator(2))
        if i:
            ax.tick_params(labelleft=False)
            axr.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Gene recall@1")
            axr.set_ylabel("Causal kept", fontsize=6)
    P._share_y(axes)
    for a in raxes:
        a.set_xlabel("AF threshold t")
    raxes[0].legend(handles=P._pop_legend(pops, colors), loc="upper left", bbox_to_anchor=(0.0, -0.75), ncol=6, fontsize=5.0,
                    handlelength=0.7, columnspacing=0.5)
    style.panel_label(axes[0], label)


def it4_fig3(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.15], hspace=0.45, left=0.08, right=0.97, top=0.95, bottom=0.08)
    _p_burden_nstar(fig, gs[0], t, cfg, "a")
    bottom = gs[1].subgridspec(1, 3, width_ratios=[1.0, 1.15, 0.95], wspace=0.95)
    P._p_predictor_n(fig, bottom[0, 0], {"fig3_predictor": t["it4_fig3_predictor"]}, cfg, "b", stack_key=True)
    _p_threshold_recall(fig, bottom[0, 1], t, cfg, "c")
    P._p_recall_n(fig.add_subplot(bottom[0, 2]), t, cfg, "d")
    return fig


# --------------------------------------------------------------------------------------------
# Fig 1 — design schematic, iteration 4 (configuration, with disease counts from it4_strata_recall)
# --------------------------------------------------------------------------------------------
def it4_fig1(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    """The iteration-3 schematic redrawn for iteration 4: the 300-disease union (counts read from the union rows of
    it4_strata_recall, never typed), exploratory out-of-reference groups, the calibrated rescue, and the
    threshold curve in Fig. 3."""
    st = t["it4_strata_recall"]
    u = st[st.analysis_set == "union"].groupby("stratum").n_diseases.max()
    n_set = st.groupby("analysis_set").apply(lambda d: d.groupby("stratum").n_diseases.max().sum())
    per = f"{u.min()}" if u.min() == u.max() else f"{u.min()}–{u.max()}"
    floor = cfg4["catalogue_v3"]["min_per_primary_hpo_branch"]
    catalogue = [f"{n_set['union']} diseases, one causal gene each",
                 f"(v2 {n_set['v2']} + v3 {n_set['union'] - n_set['v2']})",
                 f"{per} per AD/AR × missense/nonsense",
                 f"≥{floor} per HPO organ system where possible",
                 "ClinVar time split (new since 2024)"]
    added = cfg4["out_of_reference_groups_added"]
    chips = [(f"{v['label']} ({v['n']})", OUT_OF_REFERENCE) for v in cfg["out_of_reference_groups"].values()] + \
            [(f"{v['label']} ({v['n']}, {v['status']})", OUT_OF_REFERENCE) for v in added.values()]
    r = cfg4["rescue"]
    rescue = ["groups gnomAD lacks + unrelated", "leave-one-out panel of the group,",
              f"{r['local_rule_primary']} rule; controls, matched N"]
    fig = plt.figure(figsize=(WIDTH, 4.25))
    P._draw_design(fig.add_axes([0, 0, 1, 1]), cfg, tags=("→ Fig. 3", "→ Fig. 4", "→ Fig. 3"),
                   catalogue_lines=catalogue, oor_chips=chips, rescue_lines=rescue,
                   ranking_note=["(DeepRare: disease level,", f"first {n_set['v2']} diseases)"])
    return fig


# --------------------------------------------------------------------------------------------
# Fig 4 — populations absent from the reference
# --------------------------------------------------------------------------------------------
def _p_residual(ax, t, cfg, cfg4, label):
    groups = _groups(cfg, cfg4)
    rb = t["it4_rescue_burden"]
    rb = rb[rb.panel == "gnomad_only"].set_index("group")
    for y, g in enumerate(groups):
        r = rb.loc[g]
        ax.hlines(y, r.ci_low, r.ci_high, color=_gcolor(cfg, g), lw=1.0)
        ax.plot(r.pct_surviving, y, "o", ms=4.2, mfc=_gmfc(cfg, cfg4, g), mec=_gcolor(cfg, g), mew=0.8)
    ax.set_yticks(range(len(groups)), [_short(g) for g in groups])
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.axhline(len(groups) - len(cfg["same_callset_controls"]) - 0.5, color=INK["grid"], lw=0.8)
    hi = rb.loc[groups, ["pct_surviving", "ci_high"]].max().max()
    ax.set_xlim(0, 1.1 * hi)   # headroom so the right-most marker is not cut by the frame
    ax.set_xlabel("% of intrinsic candidates\nsurviving group-max < 0.01")
    ax.set_title("Residual candidates", loc="left")
    style.panel_label(ax, label)


def _p_recall_loss(fig, spec, t, cfg, cfg4, label):
    """Paired recall@1 difference to the declared reference, every tool; shaded band = the ±0.10 equivalence margin."""
    groups = _groups(cfg, cfg4, controls=False)
    rc = t["it4_recall_contrast"]
    margin = float(cfg["deeprare_scaleup"]["equivalence_margin_recall_at_1"])
    declared = {g: "+".join(v) for g, v in cfg4["fig4_reference"].items()}
    rc = rc[(rc.cohort == "HGDP") & (rc.rule == "grpmax") & (rc.k == 1)]
    tools = [x for x in cfg["ranking_tools"] if x in set(rc.tool)]
    sub = spec.subgridspec(1, len(tools), wspace=0.1)
    axes = [fig.add_subplot(sub[0, i]) for i in range(len(tools))]
    for i, (ax, tool) in enumerate(zip(axes, tools)):
        d, aset = _pick(rc[(rc.tool == tool) & (rc.metric == TOOL_METRIC[tool])])
        ax.axvspan(-margin, margin, color=INK["grid"], alpha=0.5, lw=0, zorder=0)
        for y, g in enumerate(groups):
            r = d[(d.group == g) & (d.reference == declared[g])]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.hlines(y, r.ci_low, r.ci_high, color=OUT_OF_REFERENCE, lw=0.9)
            ax.plot(r.difference, y, "o", ms=4, mfc=_gmfc(cfg, cfg4, g), mec=OUT_OF_REFERENCE, mew=0.8)
            if r.family in ("primary", "primary_v2_posthoc") and not np.isnan(r.p_holm) and r.p_holm < 0.05:
                ax.annotate("*", xy=(r.ci_high, y), xytext=(5, -1), textcoords="offset points", fontsize=8,
                            va="center", ha="center", color=OUT_OF_REFERENCE)
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(axis="x", labelsize=5.6)
        ax.set_yticks(range(len(groups)), [_short(g) for g in groups] if i == 0 else [])
        ax.set_ylim(len(groups) - 0.5, -0.5)
        ax.set_title(f"{tool}\n{SET_LABEL.get(aset, aset)}", loc="left", fontsize=6.0)
    P._share_x(axes)
    axes[len(axes) // 2].set_xlabel("Recall@1 minus declared reference\n(paired; band ±margin; * Holm p < 0.05)")
    style.panel_label(axes[0], label, x=-0.5)


def _p_rescue_it4(ax, t, cfg, cfg4, label):
    """gnomAD only (open) -> + unrelated local panel, point AF (x) and faf95 (filled), every group."""
    groups = _groups(cfg, cfg4)
    rb = t["it4_rescue_burden"]
    for y, g in enumerate(groups):
        c = _gcolor(cfg, g)
        a = rb[(rb.group == g) & (rb.panel == "gnomad_only")].iloc[0].pct_surviving
        pts = {r: rb[(rb.group == g) & (rb.panel == "pruned") & (rb.local_rule == r)] for r in ("point_af", "faf95")}
        f = pts["faf95"].iloc[0]
        ax.annotate("", xy=(f.pct_surviving, y), xytext=(a, y),
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9, shrinkA=3, shrinkB=3))
        ax.plot(a, y, "o", mfc=style.SURFACE, mec=c, ms=4.5)
        ax.plot(f.pct_surviving, y, "o", color=c, ms=4.5)
        ax.plot(pts["point_af"].iloc[0].pct_surviving, y, "x", color=c, ms=4, mew=0.9)
        ax.annotate(f"n={f.panel_n:.0f}", xy=(a, y), xytext=(4, 4), textcoords="offset points", fontsize=5.2,
                    color=INK["secondary"])
    ax.set_yticks(range(len(groups)), [_short(g) for g in groups])
    ax.set_ylim(len(groups) - 0.5, -0.6)
    ax.axhline(len(groups) - len(cfg["same_callset_controls"]) - 0.5, color=INK["grid"], lw=0.8)
    # headroom so the "n=" label of the right-most point stays inside the frame
    ax.set_xlim(0, 1.3 * rb[rb.group.isin(groups) & (rb.panel == "gnomad_only")].pct_surviving.max())
    ax.set_xlabel("% surviving group-max")
    ax.set_title("Local-panel rescue (unrelated, leave-one-out)", loc="left", fontsize=7)
    ax.legend(handles=P._legend_handles([
        ("gnomAD only", dict(ls="", marker="o", mfc=style.SURFACE, mec=INK["secondary"], ms=4)),
        ("+ panel, faf95", dict(ls="", marker="o", color=INK["secondary"], ms=4)),
        ("+ panel, point AF", dict(ls="", marker="x", color=INK["secondary"], ms=4))]),
        loc="lower right", fontsize=5.4)
    style.panel_label(ax, label)


def _p_rescue_effect(fig, spec, t, cfg, cfg4, label):
    """Left: candidate drop beyond the reference's at matched N, and the recall@1 change beyond the reference's.
    Right: probability that the local panel alone filters a causal allele at group frequency q."""
    oor = _groups(cfg, cfg4, exploratory=False, controls=False)
    outer = spec.subgridspec(1, 2, wspace=0.3, width_ratios=[2, 1.1])
    sub = outer[0, 0].subgridspec(1, 2, wspace=0.1)
    a1, a2 = fig.add_subplot(sub[0, 0]), fig.add_subplot(sub[0, 1])
    a3 = fig.add_subplot(outer[0, 1])
    rb = t["it4_rescue_burden"]
    rr, aset = _pick(t["it4_rescue_recall"][(t["it4_rescue_recall"].metric == "gene") & (t["it4_rescue_recall"].k == 1)])
    shades = {"point_af": INK["muted"], "faf95": OUT_OF_REFERENCE}
    for y, g in enumerate(oor):
        for off, rule in ((-0.15, "point_af"), (0.15, "faf95")):
            m = rb[(rb.group == g) & (rb.panel == "matched") & (rb.local_rule == rule)]
            if not m.empty:
                m = m.iloc[0]
                a1.hlines(y + off, m.did_ci_low, m.did_ci_high, color=shades[rule], lw=0.9)
                a1.plot(m.drop_did, y + off, "o", color=shades[rule], ms=3.6)
            rule_name = {"point_af": "rescue_point_af_pruned", "faf95": "rescue_faf95_pruned"}[rule]
            r = rr[(rr.group == g) & (rr.rescue_rule == rule_name)]
            if r.empty and rule == "point_af":
                r = rr[(rr.group == g) & (rr.rescue_rule == "rescue_point_af_unpruned")]
            if not r.empty:
                r = r.iloc[0]
                a2.hlines(y + off, r.did_ci_low, r.did_ci_high, color=shades[rule], lw=0.9)
                a2.plot(r.did_vs_reference, y + off, "o", color=shades[rule], ms=3.6)
    for ax in (a1, a2):
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_ylim(len(oor) - 0.5, -0.5)
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.tick_params(axis="x", labelsize=5.6)
    a1.set_yticks(range(len(oor)), [_short(g) for g in oor])
    a2.set_yticks(range(len(oor)), [])
    a1.set_xlabel("Extra candidate drop\nvs reference (pp, N matched)", fontsize=6)
    a2.set_xlabel(f"Extra recall@1 change\nvs reference, {SET_LABEL.get(aset, aset)}", fontsize=6)
    a1.legend(handles=P._legend_handles([(LOCAL_RULE_LABEL[r], dict(ls="", marker="o", color=c, ms=3.6))
                                         for r, c in shades.items()]), loc="lower right", fontsize=5.4)
    h = t["it4_rescue_harm_analytic"]
    ns = sorted(h.panel_n.unique())
    matched = t["it4_rescue_burden"]
    matched = matched[(matched.panel == "matched") & matched.group.isin(oor)].panel_n
    want = [int(round(matched.min())) if len(matched) else min(ns), int(round(t["it4_rescue_burden"].query("panel == 'pruned'").panel_n.max())), max(ns)]
    show = [n for n in ns if n in want]
    for n, ls in zip(show, ("-", "--", ":", "-.")):
        for rule in ("point_af", "faf95"):
            d = h[(h.panel_n == n) & (h.local_rule == rule)].sort_values("founder_af")
            a3.plot(d.founder_af, d.p_filtered, ls, color=shades[rule], lw=0.9, marker="o", ms=2)
    a3.set_xscale("log")
    qs = sorted(h.founder_af.unique())
    a3.set_xticks(qs, [f"{q:g}" for q in qs], fontsize=5.2)
    a3.xaxis.set_minor_locator(plt.NullLocator())
    a3.set_ylim(0, 1)
    a3.set_xlabel("Causal allele frequency in the group (q)", fontsize=6)
    a3.set_ylabel("P(filtered by panel)", fontsize=6)
    a3.legend(handles=P._legend_handles([(f"n = {n}", dict(color=INK["secondary"], ls=ls)) for n, ls in zip(show, ("-", "--", ":", "-."))]),
              loc="upper left", fontsize=5.2)
    a3.set_title("Harm", loc="left", fontsize=6.5)
    style.panel_label(a1, label, x=-0.5)


def it4_fig4(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 6.4))
    rows = fig.add_gridspec(2, 1, hspace=0.6, left=0.1, right=0.97, top=0.94, bottom=0.11, height_ratios=[1, 0.72])
    top = rows[0].subgridspec(1, 3, width_ratios=[0.8, 1.5, 1.0], wspace=0.55)
    _p_residual(fig.add_subplot(top[0, 0]), t, cfg, cfg4, "a")
    _p_recall_loss(fig, top[0, 1], t, cfg, cfg4, "b")
    _p_rescue_it4(fig.add_subplot(top[0, 2]), t, cfg, cfg4, "c")
    _p_rescue_effect(fig, rows[1], t, cfg, cfg4, "d")
    return fig


# --------------------------------------------------------------------------------------------
# Fig 5 — predictors that take allele frequency as input
# --------------------------------------------------------------------------------------------
def it4_fig5(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    fig = plt.figure(figsize=(WIDTH, 3.4))
    gs = fig.add_gridspec(1, 3, wspace=0.45, left=0.08, right=0.97, top=0.88, bottom=0.3)
    ax1, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(3))
    did, aset = _pick(t["it4_predictor_did"])
    did = did[did.k == 1]
    groups = list(dict.fromkeys(did.group))
    shade = {"BayesDel_addAF-BayesDel_noAF": OUT_OF_REFERENCE, "ClinPred-REVEL": INK["muted"]}
    for y, g in enumerate(groups):
        for off, (cn, c) in zip((-0.15, 0.15), shade.items()):
            r = did[(did.group == g) & (did.contrast == cn)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax1.hlines(y + off, r.ci_low, r.ci_high, color=c, lw=0.9)
            ax1.plot(r.did, y + off, "o", color=c, ms=3.4)
    ax1.set_yticks(range(len(groups)), [_short(g) for g in groups], fontsize=5.8)
    ax1.set_ylim(len(groups) - 0.5, -0.5)
    ax1.axvline(0, color=INK["muted"], lw=0.8, ls=":")
    ax1.set_xlabel("VEP-only recall@1 DiD\n(AF-input minus AF-free, group minus reference)", fontsize=6)
    ax1.set_title(f"Paired predictor contrast\n{SET_LABEL.get(aset, aset)}", loc="left", fontsize=6.5)
    ax1.legend(handles=P._legend_handles([(k.replace("-", " − "), dict(ls="", marker="o", color=c, ms=3.4))
                                          for k, c in shade.items()]), loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=1, fontsize=5.2)
    style.panel_label(ax1, "a", x=-0.45)

    sp = t["it4_source_presence"]
    sp = sp[sp.frequency_source != "all"]
    groups2 = list(dict.fromkeys(sp.group))
    src = {"in_source": INK["muted"], "absent": OUT_OF_REFERENCE}
    srcs = [s for s in sp.frequency_source.unique()]
    for y, g in enumerate(groups2):
        for off, s in zip((-0.15, 0.15), srcs):
            r = sp[(sp.group == g) & (sp.frequency_source == s)]
            if r.empty:
                continue
            r = r.iloc[0]
            c = src.get(s, OUT_OF_REFERENCE)
            ax2.hlines(y + off, r.ci_low, r.ci_high, color=c, lw=0.9)
            ax2.plot(r.did, y + off, "o", color=c, ms=3.4)
    ax2.set_yticks(range(len(groups2)), [_short(g) for g in groups2], fontsize=5.8)
    ax2.set_ylim(len(groups2) - 0.5, -0.5)
    ax2.axvline(0, color=INK["muted"], lw=0.8, ls=":")
    ax2.set_xlabel("addAF − noAF pass-rate DiD", fontsize=6)
    ax2.set_title("By presence in the\npredictor's AF source", loc="left", fontsize=6.5)
    ax2.legend(handles=P._legend_handles([(s.replace("_", " "), dict(ls="", marker="o", color=src.get(s, OUT_OF_REFERENCE), ms=3.4))
                                          for s in srcs]), loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, fontsize=5.2)
    style.panel_label(ax2, "b", x=-0.45)

    em = t["it4_g5b_emulation"]
    conds = ["observed", "emulated", "emulated_leave_self_out"]
    cl = {"observed": "observed", "emulated": "emulated, group AF", "emulated_leave_self_out": "emulated, leave-self-out"}
    groups3 = list(dict.fromkeys(em.group))
    for y, g in enumerate(groups3):
        for off, (cn, mk) in zip((-0.2, 0, 0.2), zip(conds, ("o", "s", "D"))):
            r = em[(em.group == g) & (em.condition == cn)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax3.hlines(y + off, r.ci_low, r.ci_high, color=OUT_OF_REFERENCE, lw=0.9)
            ax3.plot(r.amplification, y + off, mk, ms=3.4, mfc=OUT_OF_REFERENCE if cn == "observed" else style.SURFACE,
                     mec=OUT_OF_REFERENCE)
    ax3.axvline(1, color=INK["muted"], lw=0.8, ls=":")
    ax3.set_xscale("log", base=2)
    ax3.set_xticks([0.5, 1, 2], ["0.5", "1", "2"])
    ax3.xaxis.set_minor_locator(plt.NullLocator())
    ax3.set_yticks(range(len(groups3)), [_short(g) for g in groups3], fontsize=5.8)
    ax3.set_ylim(len(groups3) - 0.5, -0.5)
    ax3.set_xlabel("AF-input amplification vs controls", fontsize=6)
    ax3.set_title("Emulated recompute\n(gate G5b)", loc="left", fontsize=6.5)
    ax3.legend(handles=P._legend_handles([(cl[c], dict(ls="", marker=m, mec=OUT_OF_REFERENCE,
                                                       mfc=OUT_OF_REFERENCE if c == "observed" else style.SURFACE, ms=3.4))
                                          for c, m in zip(conds, ("o", "s", "D"))]), loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=1, fontsize=5.2)
    style.panel_label(ax3, "c", x=-0.45)
    return fig


# --------------------------------------------------------------------------------------------
# Supplementary figures
# --------------------------------------------------------------------------------------------
def it4_supp_model(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    """Burden-to-recall model: population and stratum terms with and without log2(candidates), each analysis set."""
    m = t["it4_burden_recall_model"]
    sets = [s for s in ("v2", "union") if (m.analysis_set == s).any()]
    fig, axes = plt.subplots(1, len(sets), figsize=(WIDTH, 3.4), squeeze=False, sharey=True)
    pop = m[m.term.str.startswith("population:")]
    terms = sorted(pop.term.unique())      # one row order for every panel (the axis is shared; a set may lack a group)
    for ax, s in zip(axes[0], sets):
        d = pop[pop.analysis_set == s]
        for off, (mod, c) in zip((-0.15, 0.15), (("unadjusted", INK["muted"]), ("adjusted", OUT_OF_REFERENCE))):
            for y, term in enumerate(terms):
                rr = d[(d.term == term) & (d.model == mod)]
                if rr.empty:
                    continue
                r = rr.iloc[0]
                ax.hlines(y + off, r.ci_low, r.ci_high, color=c, lw=0.9)
                ax.plot(r.estimate, y + off, "o", color=c, ms=3.4)
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_yticks(range(len(terms)), [x.split(":")[1] for x in terms])
        ax.set_ylim(len(terms) - 0.5, -0.5)
        ax.set_xlabel("log-odds of gene hit@1 vs CEU")
        ax.set_title(SET_LABEL[s], loc="left", fontsize=7)
        ax.legend(handles=P._legend_handles([("without burden", dict(ls="", marker="o", color=INK["muted"], ms=3.4)),
                                             ("given log2(candidates)", dict(ls="", marker="o", color=OUT_OF_REFERENCE, ms=3.4))]),
                  loc="lower left", fontsize=5.6)
    return fig


def it4_supp_strata(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    """Recall@1 difference to the reference within each case stratum."""
    st, aset = _pick(t["it4_strata_recall"])
    st = st[st.reference.notna()]
    strata = sorted(st.stratum.unique())
    fig, axes = plt.subplots(1, len(strata), figsize=(WIDTH, 3.2), sharey=True)
    groups = list(dict.fromkeys(st.group))
    for ax, s in zip(axes, strata):
        for y, g in enumerate(groups):
            r = st[(st.group == g) & (st.stratum == s)]
            if r.empty:
                continue
            r = r.iloc[0]
            c = OUT_OF_REFERENCE if r.cohort == "HGDP" else style.population_colors(cfg["populations_1kg"])[g]
            ax.hlines(y, r.diff_ci_low, r.diff_ci_high, color=c, lw=0.9)
            ax.plot(r.difference, y, "o", color=c, ms=3.4)
        ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
        ax.set_title(s.replace("_", " "), loc="left", fontsize=7)
        ax.xaxis.set_major_locator(MaxNLocator(3))
    axes[0].set_yticks(range(len(groups)), [_label(cfg, cfg4, g) for g in groups], fontsize=5.8)
    axes[0].set_ylim(len(groups) - 0.5, -0.5)
    axes[len(axes) // 2].set_xlabel(f"Gene recall@1 minus reference, by stratum, {SET_LABEL.get(aset, aset)}")
    return fig


def it4_supp_deeprare(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    """DeepRare replicate: group contrasts in the original and the repeated run; agreement between runs and between judges."""
    rc = t["it4_deeprare_replicate_contrast"]
    rc = rc[(rc.level == "strict") & (rc.k == 1)]
    ag = t["it4_deeprare_agreement"]
    fig = plt.figure(figsize=(WIDTH, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.3, 1], wspace=0.45, left=0.13, right=0.97, top=0.88, bottom=0.18)
    ax = fig.add_subplot(gs[0, 0])
    rows = list(rc.itertuples())
    for y, r in enumerate(rows):
        c = OUT_OF_REFERENCE if r.arm == "hgdp" else INK["secondary"]
        ax.hlines(y - 0.15, r.orig_ci_low, r.orig_ci_high, color=c, lw=0.8)
        ax.plot(r.diff_original, y - 0.15, "o", mfc=style.SURFACE, mec=c, ms=3.4)
        ax.hlines(y + 0.15, r.rep_ci_low, r.rep_ci_high, color=c, lw=0.8)
        ax.plot(r.diff_replicate, y + 0.15, "o", color=c, ms=3.4)
    ax.axvline(0, color=INK["muted"], lw=0.8, ls=":")
    ax.set_yticks(range(len(rows)), [f"{_label(cfg, cfg4, r.group)}" for r in rows], fontsize=5.6)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlabel("Strict recall@1 minus reference (20 diseases)")
    ax.legend(handles=P._legend_handles([("original run", dict(ls="", marker="o", mfc=style.SURFACE, mec=INK["secondary"], ms=3.4)),
                                         ("replicate", dict(ls="", marker="o", color=INK["secondary"], ms=3.4))]),
              loc="lower right", fontsize=5.4)
    style.panel_label(ax, "a", x=-0.35)
    ax2 = fig.add_subplot(gs[0, 1])
    sel = ag[((ag.comparison == "replicate_vs_original") & (ag.arm == "all")) | (ag.comparison != "replicate_vs_original")]
    sel = sel[sel.level == "strict"]
    lab = {"replicate_vs_original": "replicate vs original", "sonnet_vs_haiku_per_proposal": "Sonnet vs Haiku, per answer",
           "sonnet_vs_stored_per_case": "Sonnet vs stored judge", "haiku_retest_vs_stored_per_case": "Haiku retest vs stored"}
    names = [f"{lab[r.comparison]}{'' if r.k == 0 else f' @{r.k}'}" for r in sel.itertuples()]
    ax2.barh(range(len(sel)), sel.kappa, color=[OUT_OF_REFERENCE if c == "replicate_vs_original" else INK["muted"]
                                                for c in sel.comparison], height=0.6)
    ax2.set_yticks(range(len(sel)), names, fontsize=5.4)
    ax2.set_ylim(len(sel) - 0.5, -0.5)
    ax2.set_xlim(0, 1)
    ax2.set_xlabel("Cohen's kappa (strict match)")
    style.panel_label(ax2, "b", x=-0.9)
    return fig


def it4_supp_rescue(t: dict, cfg: dict, cfg4: dict) -> plt.Figure:
    """Rescue detail: every panel variant per group and local rule; ClinVar P/LP alleles removed."""
    groups = _groups(cfg, cfg4)
    rb = t["it4_rescue_burden"]
    variants = [("unpruned", "point_af"), ("pruned", "point_af"), ("pruned", "faf95"), ("matched", "point_af"), ("matched", "faf95"),
                ("cross_callset", "point_af"), ("cross_callset", "faf95")]
    fig = plt.figure(figsize=(WIDTH, 3.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.5, left=0.13, right=0.97, top=0.9, bottom=0.15)
    ax = fig.add_subplot(gs[0, 0])
    cols = style.CATEGORICAL
    for j, (pn, lr) in enumerate(variants):
        for y, g in enumerate(groups):
            r = rb[(rb.group == g) & (rb.panel == pn) & (rb.local_rule == lr)]
            if r.empty:
                continue
            r = r.iloc[0]
            yy = y + (j - 3) * 0.1
            ax.hlines(yy, r.ci_low, r.ci_high, color=cols[j], lw=0.7)
            ax.plot(r.pct_surviving, yy, "o" if lr == "faf95" else "x", color=cols[j], ms=2.8)
    ax.set_yticks(range(len(groups)), [_short(g) for g in groups], fontsize=5.8)
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.set_xlim(left=0)
    ax.set_xlabel("% of intrinsic candidates surviving group-max")
    ax.legend(handles=P._legend_handles([(f"{pn.replace('_', ' ')}, {LOCAL_RULE_LABEL[lr]}",
                                          dict(ls="", marker="o" if lr == "faf95" else "x", color=cols[j], ms=3))
                                         for j, (pn, lr) in enumerate(variants)]), loc="lower right", fontsize=5.0)
    style.panel_label(ax, "a", x=-0.3)
    ax2 = fig.add_subplot(gs[0, 1])
    hc = t["it4_rescue_harm_clinvar"]
    hg = [g for g in groups if g in set(hc.group)]
    for off, (lr, c) in zip((-0.15, 0.15), (("point_af", INK["muted"]), ("faf95", OUT_OF_REFERENCE))):
        d = hc[hc.local_rule == lr].set_index("group").reindex(hg)
        ax2.barh(np.arange(len(hg)) + off, d.share_removed.fillna(0), height=0.28, color=c, label=LOCAL_RULE_LABEL[lr])
    ax2.set_yticks(range(len(hg)), [_short(g) for g in hg], fontsize=5.8)
    ax2.set_ylim(len(hg) - 0.5, -0.5)
    ax2.set_xlim(0, 1)
    ax2.set_xlabel("Share of carried ClinVar P/LP candidates\nremoved by the local panel")
    ax2.legend(loc="lower right", fontsize=5.4)
    style.panel_label(ax2, "b", x=-0.6)
    return fig


FIGURES_IT4 = {
    "it4_fig1": (it4_fig1, ["it4_strata_recall"]),
    "it4_fig2": (it4_fig2, ["fig2_funnel", "fig2_disparity", "it4_predictor_shift", "it4_recall_by_rule",
                            "it4_burden_recall_curve", "it4_burden_recall_model"]),
    "it4_fig3": (it4_fig3, ["it4_fig3_burden", "it4_fig3_predictor", "it4_threshold_recall", "fig3_recall"]),
    "it4_fig4": (it4_fig4, ["it4_rescue_burden", "it4_recall_contrast", "it4_rescue_recall", "it4_rescue_harm_analytic"]),
    "it4_fig5": (it4_fig5, ["it4_predictor_did", "it4_source_presence", "it4_g5b_emulation"]),
    "it4_supp_model": (it4_supp_model, ["it4_burden_recall_model"]),
    "it4_supp_strata": (it4_supp_strata, ["it4_strata_recall"]),
    "it4_supp_deeprare": (it4_supp_deeprare, ["it4_deeprare_replicate_contrast", "it4_deeprare_agreement"]),
    "it4_supp_rescue": (it4_supp_rescue, ["it4_rescue_burden", "it4_rescue_harm_clinvar"]),
}
