"""Publication style for the iteration-5 manuscript figures (Nature-style), replacing SciencePlots for these figures only.

Type: Arial/Helvetica, 6-8 pt, nothing below 5 pt. Axes: left and bottom spines only, 0.5 pt, outward ticks, no grid.
Layout: every axis is placed in millimetres from the top-left corner of a 180 mm (double-column) figure, so panel letters,
step headers and legends align across figures. Output: PDF and SVG with text kept as text (editable in Illustrator), and a
600 dpi PNG.

Colour roles (checked with the dataviz validator for colour-vision deficiency, all pairs):
  stages       pale band + dark text, only in step headers and the Fig. 1 schematic (never a data colour)
  predictors   frequency-free: dark blue, green, sky blue (circles); uses allele frequency: vermillion, orange (triangles)
  local panel  gnomAD only: grey (open); FAF rule: wine; naive rule: pink (dashed where drawn as a line)
  data ink     black for the prioritisation tools and medians, grey for secondary series
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch  # noqa: E402

MM = 1 / 25.4
WIDTH_MM = 180.0

INK = {"primary": "#1a1a1a", "secondary": "#4d4d4d", "muted": "#8a8a8a", "rule": "#cfcfcb", "zebra": "#f3f3f1",
       "band": "#e9e9e5", "surface": "#ffffff"}

# (pale fill, dark text) per pipeline stage
STAGE = {"input": ("#f1f1ef", "#3a3a3a"), "frequency": ("#e8eef8", "#284f8f"), "predictor": ("#e8f3ec", "#24653d"),
         "prioritisation": ("#fbf0dc", "#7d5200"), "varied": ("#f6eef3", "#6e1f4a")}

PRED_FREE = ["BayesDel_noAF", "REVEL", "AlphaMissense"]
PRED_AF = ["BayesDel_addAF", "ClinPred"]
PREDICTORS = PRED_FREE + PRED_AF
PRED_LABEL = {"BayesDel_noAF": "BayesDel", "REVEL": "REVEL", "AlphaMissense": "AlphaMissense", "BayesDel_addAF": "BayesDel + AF",
              "ClinPred": "ClinPred"}
PRED_COLOR = {"BayesDel_noAF": "#1F4E9C", "REVEL": "#009E73", "AlphaMissense": "#56B4E9", "BayesDel_addAF": "#D55E00",
              "ClinPred": "#E69F00"}
PRED_MARKER = {p: ("o" if p in PRED_FREE else "^") for p in PREDICTORS}

RULE_COLOR = {"gnomad": "#8a8a8a", "faf95": "#882255", "point_af": "#CC79A7"}
RULE_LABEL = {"gnomad": "database only", "faf95": "+ local panel, FAF rule", "point_af": "+ local panel, naive rule"}

MOCK_TEXT = "MOCK DATA — illustrative, not results"


def apply() -> None:
    matplotlib.rcdefaults()
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 6.5,
        "axes.titlesize": 7,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 4,
        "axes.labelsize": 6.5,
        "axes.labelcolor": INK["primary"],
        "axes.labelpad": 2.5,
        "axes.linewidth": 0.5,
        "axes.edgecolor": INK["secondary"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "axes.facecolor": INK["surface"],
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "xtick.color": INK["secondary"],
        "ytick.color": INK["secondary"],
        "xtick.labelcolor": INK["primary"],
        "ytick.labelcolor": INK["primary"],
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 2.2,
        "ytick.major.size": 2.2,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.minor.size": 1.2,
        "ytick.minor.size": 1.2,
        "xtick.major.pad": 1.8,
        "ytick.major.pad": 1.8,
        "lines.linewidth": 0.9,
        "lines.markersize": 3.4,
        "legend.fontsize": 6,
        "legend.frameon": False,
        "figure.facecolor": INK["surface"],
        "savefig.facecolor": INK["surface"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.default": "regular",
    })


# ------------------------------------------------------------------------------------------------------------------
# millimetre layout (origin: top-left corner of the figure)
# ------------------------------------------------------------------------------------------------------------------
def figure(height_mm: float):
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
    fig._mm = (WIDTH_MM, height_mm)
    return fig


def _fx(fig, x):
    return x / fig._mm[0]


def _fy(fig, y):
    return 1 - y / fig._mm[1]


def axes(fig, x, y, w, h, **kw):
    W, H = fig._mm
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def text(fig, x, y, s, **kw):
    kw.setdefault("color", INK["primary"])
    return fig.text(_fx(fig, x), _fy(fig, y), s, **kw)


def panel_letter(fig, x, y, letter):
    return text(fig, x, y, letter, fontsize=8, fontweight="bold", va="baseline", ha="left")


def panel_title(fig, x, y, title):
    return text(fig, x, y, title, fontsize=6.8, fontweight="bold", va="baseline", ha="left")


def overlay(fig):
    """One transparent axis over the whole figure in millimetre units (y down); circles stay round because the limits
    have the figure's own aspect ratio."""
    if getattr(fig, "_overlay", None) is None:
        W, H = fig._mm
        ax = fig.add_axes([0, 0, 1, 1], zorder=5)
        ax.axis("off"); ax.set_xlim(0, W); ax.set_ylim(H, 0)
        ax.patch.set_alpha(0)
        fig._overlay = ax
    return fig._overlay


def step_header(fig, x0, x1, y, number, title, kind, h=5.0):
    """Pale rounded band across the columns of one pipeline stage, with the stage number in a dark disc."""
    fill, ink = STAGE[kind]
    ov = overlay(fig)
    ov.add_patch(FancyBboxPatch((x0, y), x1 - x0, h, boxstyle="round,pad=0,rounding_size=1.2", lw=0, facecolor=fill,
                                zorder=0))
    r = 1.7
    cx, cy = x0 + 1.5 + r, y + h / 2
    ov.add_patch(Circle((cx, cy), r, facecolor=ink, lw=0, zorder=1))
    ov.text(cx, cy, str(number), fontsize=6.2, fontweight="bold", color="white", ha="center", va="center_baseline", zorder=2)
    ov.text(cx + r + 1.6, cy, title, fontsize=7, fontweight="bold", color=ink, ha="left", va="center_baseline", zorder=2)


def text_width_mm(fig, artist):
    bb = artist.get_window_extent(renderer=fig.canvas.get_renderer())
    return bb.width / fig.dpi / MM


def row_title(fig, x, y, title, subtitle=""):
    t = text(fig, x, y, title, fontsize=7.2, fontweight="bold", va="baseline", ha="left")
    if subtitle:
        text(fig, x + text_width_mm(fig, t) + 2.0, y, subtitle, fontsize=6.5, color=INK["muted"], va="baseline", ha="left")
    return t


# ------------------------------------------------------------------------------------------------------------------
# forest-style rows
# ------------------------------------------------------------------------------------------------------------------
def rows(ax, labels, *, show=True, colors=None, zebra=True, headroom=0.95):
    """Categorical rows top to bottom with light alternating bands; the y spine is hidden (rows are named, not measured)."""
    n = len(labels)
    ax._nrows = n
    if zebra:
        for i in range(n):
            if i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color=INK["zebra"], lw=0, zorder=0)
    ax.set_ylim(n - 0.5, -headroom)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels if show else [""] * n)
    ax.tick_params(axis="y", length=0, pad=2.5)
    ax.spines["left"].set_visible(False)
    if colors and show:
        for tick, c in zip(ax.get_yticklabels(), colors):
            tick.set_color(c)


def ref_line(ax, x, **kw):
    """Vertical reference line over the data rows only, so the headroom above the first row stays free for labels."""
    kw.setdefault("color", INK["rule"])
    n = getattr(ax, "_nrows", None)
    if n is None:
        ax.axvline(x, lw=0.6, zorder=1, **kw)
    else:
        ax.plot([x, x], [-0.5, n - 0.5], lw=0.6, zorder=1, solid_capstyle="butt", **kw)


def band(ax, lo, hi, **kw):
    """Shaded vertical band over the data rows only."""
    kw.setdefault("color", INK["band"])
    n = getattr(ax, "_nrows", 1)
    ax.fill_betweenx([-0.5, n - 0.5], lo, hi, lw=0, zorder=0.5, **kw)


def log_ratio_axis(ax, lo, hi, ticks=None):
    from matplotlib.ticker import FixedLocator, NullLocator
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    if ticks is None:
        ticks = (0.5, 0.75, 1, 1.5, 2, 3) if hi / lo < 5 else (0.25, 0.5, 1, 2, 4, 8, 16)
    shown = [t for t in ticks if lo <= t <= hi]
    ax.xaxis.set_major_locator(FixedLocator(shown)); ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([f"{t:g}" for t in shown])


def point(ax, x, y, lo=None, hi=None, *, color, marker="o", filled=True, ms=3.4, lw=0.7, zorder=3):
    """A point estimate with an optional interval. Filled markers get a thin white ring so overlapping marks stay apart;
    open markers are drawn with a coloured edge on white."""
    if lo is not None and hi is not None:
        ax.plot([lo, hi], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=zorder - 1)
    if filled:
        ax.plot([x], [y], ls="", marker=marker, ms=ms, mfc=color, mec=INK["surface"], mew=0.45, zorder=zorder)
    else:
        ax.plot([x], [y], ls="", marker=marker, ms=ms - 0.3, mfc=INK["surface"], mec=color, mew=0.8, zorder=zorder)


def offsets(n, span):
    import numpy as np
    return np.linspace(-span / 2, span / 2, n) if n > 1 else np.zeros(1)


# ------------------------------------------------------------------------------------------------------------------
# legends built from small drawn keys, placed in millimetres below the panels they explain
# ------------------------------------------------------------------------------------------------------------------
def legend_block(fig, x, y, heading, items, *, col_width=None, ncol=1, dy=3.0):
    """heading: bold small caption; items: (label, dict(marker=..., color=..., filled=..., ls=..., lw=..., band=...))."""
    if heading:
        text(fig, x, y, heading, fontsize=6.2, fontweight="bold", color=INK["secondary"], va="baseline")
        y += dy
    per = -(-len(items) // ncol)
    col_width = col_width or 30
    ax = overlay(fig)
    for i, (label, kw) in enumerate(items):
        c, r = divmod(i, per)
        xx, yy = x + c * col_width, y + r * dy - 1.0
        color = kw.get("color", INK["primary"])
        if kw.get("ls"):
            ax.plot([xx, xx + 4.5], [yy, yy], ls=kw["ls"], color=color, lw=kw.get("lw", 0.9),
                    solid_capstyle="butt")
        if kw.get("marker"):
            filled = kw.get("filled", True)
            ax.plot([xx + 2.25], [yy], ls="", marker=kw["marker"], ms=kw.get("ms", 3.4), color=color,
                    mfc=color if filled else INK["surface"], mec=color, mew=0.8 if not filled else 0.4)
        if kw.get("band"):
            ax.add_patch(plt.Rectangle((xx, yy - 1.0), 4.5, 2.0, facecolor=kw["band"], edgecolor=kw.get("edge", kw["band"]),
                                       lw=0.5 if kw.get("edge") else 0))
        text(fig, xx + 6.0, yy + 1.0, label, fontsize=6, va="baseline", color=INK["primary"])
    return y + per * dy


# ------------------------------------------------------------------------------------------------------------------
# bars and colour grids (Fig. 2-3 and the supplement)
# ------------------------------------------------------------------------------------------------------------------
# diverging scale: blue = better for the group than its reference, red = worse; neutral grey at no difference
DIVERGING = ["#184f95", "#3987e5", "#9ec5f4", "#efeeea", "#f4b4b3", "#e66767", "#a62b2b"]


def sequential_cmap():
    """One hue, light to dark, for absolute values such as recall."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("recall", ["#f3f6fb", "#9ec5f4", "#3987e5", "#184f95", "#0b2a57"])


def diverging_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("better_worse", DIVERGING)


def hbars(ax, ys, values, lo=None, hi=None, *, base=0.0, height=0.22, colors, edges=None, hatches=None, zorder=3):
    """Horizontal bars from `base` (0 for differences, 1 for ratios on a log axis) with 95% whiskers."""
    import numpy as np
    n = len(ys)
    edges = edges or [None] * n
    hatches = hatches or [None] * n
    for i in range(n):
        v = values[i]
        if v is None or not np.isfinite(v):
            continue
        ax.barh(ys[i], v - base, left=base, height=height, color=colors[i], edgecolor=edges[i] or colors[i],
                lw=0.5 if edges[i] else 0, hatch=hatches[i], zorder=zorder)
        if lo is not None and hi is not None and np.isfinite(lo[i]) and np.isfinite(hi[i]):
            ax.plot([lo[i], hi[i]], [ys[i], ys[i]], color=INK["primary"], lw=0.6, solid_capstyle="butt", zorder=zorder + 1)
            for x in (lo[i], hi[i]):
                ax.plot([x, x], [ys[i] - height * 0.28, ys[i] + height * 0.28], color=INK["primary"], lw=0.6, zorder=zorder + 1)


MARK_EXTRA_PT = 1.6       # the corner asterisk is this much larger than the value printed in the cell
MARK_VALUE_X = 0.42       # in grids with asterisks the value sits left of the cell centre (0.5), clear of the asterisk


def heatmap(ax, values, *, rows, cols, fmt, vmin, vmax, transform=None, resolved=None, col_gaps=(), row_gaps=(),
            show_rows=True, col_labels=None, fontsize=5.6, reverse=False, cmap=None):
    """A grid of coloured cells with the value printed in each. `transform` maps a value to the colour scale (for example
    log2 of a fold change); `resolved` (same shape, bool) marks values whose interval excludes no-difference with an asterisk.
    Missing values are left as a pale cell marked 'n/a'. Row i sits at y=i, as in rows(), so grids align with bar panels."""
    import numpy as np
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle
    cmap = cmap or (diverging_cmap().reversed() if reverse else diverging_cmap())
    norm = Normalize(vmin, vmax, clip=True)
    xs, x = [], 0.0
    for j in range(len(cols)):
        if j in col_gaps:
            x += 0.35
        xs.append(x); x += 1.0
    ys, y = [], 0.0
    for i in range(len(rows)):
        if i in row_gaps:
            y += 0.3
        ys.append(y); y += 1.0
    for i, yy in enumerate(ys):
        for j, xx in enumerate(xs):
            v = values[i][j]
            if v is None or not np.isfinite(v):
                ax.add_patch(Rectangle((xx + 0.04, yy - 0.46), 0.92, 0.92, facecolor="#f6f6f4", edgecolor="none"))
                ax.text(xx + 0.5, yy, "n/a", ha="center", va="center", fontsize=fontsize - 0.6, color=INK["muted"])
                continue
            c = transform(v) if transform else v
            rgba = cmap(norm(c))
            ax.add_patch(Rectangle((xx + 0.04, yy - 0.46), 0.92, 0.92, facecolor=rgba, edgecolor="none"))
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            ink = "white" if lum < 0.5 else INK["primary"]
            cx = xx + (MARK_VALUE_X if resolved is not None else 0.5)          # grids with marks leave room for the corner mark
            ax.text(cx, yy, fmt(v), ha="center", va="center", fontsize=fontsize, color=ink)
            if resolved is not None and bool(resolved[i][j]):          # corner mark, so the value stays centred
                ax.text(xx + 0.965, yy - 0.5, "*", ha="right", va="top", fontsize=fontsize + MARK_EXTRA_PT, color=ink)
    ax.set_xlim(-0.05, xs[-1] + 1.05)
    ax.set_ylim(ys[-1] + 0.55, -0.55)
    ax.set_yticks(ys)
    ax.set_yticklabels(rows if show_rows else [""] * len(rows))
    ax.set_xticks([xx + 0.5 for xx in xs])
    ax.set_xticklabels(col_labels or cols, rotation=40, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="both", length=0, pad=2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax._nrows = len(rows)
    return xs, ys


def colour_key(fig, x, y, w, *, vmin, vmax, ticks, labels, title, left_word, right_word, reverse=False, cmap=None):
    """A horizontal colour scale in millimetres, with words for the two ends."""
    import numpy as np
    from matplotlib.colors import Normalize
    from matplotlib.patches import Rectangle
    ov = overlay(fig)
    cmap = cmap or (diverging_cmap().reversed() if reverse else diverging_cmap())
    norm = Normalize(vmin, vmax)
    text(fig, x, y, title, fontsize=6.2, fontweight="bold", color=INK["secondary"], va="baseline")
    n = 60
    for k in range(n):
        v = vmin + (vmax - vmin) * (k + 0.5) / n
        ov.add_patch(Rectangle((x + w * k / n, y + 1.6), w / n + 0.02, 2.4, facecolor=cmap(norm(v)), edgecolor="none"))
    for tv, tl in zip(ticks, labels):
        xx = x + w * (tv - vmin) / (vmax - vmin)
        ov.plot([xx, xx], [y + 4.0, y + 4.8], color=INK["secondary"], lw=0.5)
        text(fig, xx, y + 7.2, tl, fontsize=5.6, ha="center", va="baseline", color=INK["primary"])
    text(fig, x, y + 10.0, left_word, fontsize=5.6, ha="left", va="baseline", color=INK["muted"])
    text(fig, x + w, y + 10.0, right_word, fontsize=5.6, ha="right", va="baseline", color=INK["muted"])


def watermark(fig) -> None:
    fig.text(0.5, 0.5, MOCK_TEXT, rotation=24, ha="center", va="center", fontsize=26, color="#d03b3b", alpha=0.13,
             fontweight="bold", zorder=100)


def save(fig, out_dir: Path, name: str, *, mock: bool) -> list[Path]:
    if mock:
        watermark(fig)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext, kwargs in (("png", {"dpi": 600}), ("pdf", {}), ("svg", {})):
        path = out_dir / f"{name}.{ext}"
        fig.savefig(path, **kwargs)
        paths.append(path)
    plt.close(fig)
    return paths
