"""Shared figure style: palette, typography, watermark and saving.

Typography and axes follow SciencePlots (garrettj403/SciencePlots, 'science' + 'no-latex'; no LaTeX installation needed).
Palette: Okabe-Ito (Okabe & Ito 2008), the colour-blind-safe categorical set, assigned to entities in the fixed order the
configuration lists them and never cycled; its yellow is placed last because it has too little contrast on white. Every
population line is also direct-labelled or keyed, so colour is never the only cue. Out-of-reference groups and same-callset
controls are encoded as a two-state status (wine vs muted grey) with identity carried on the axis, not by more hues.
STAGE holds the pale fill / mid band / dark text triplets (Paul Tol's pale and dark schemes) used by the design schematic,
chosen so that a pipeline stage is never read as a population.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Okabe-Ito: orange, sky blue, bluish green, blue, reddish purple, vermillion, black, yellow
CATEGORICAL = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#CC79A7", "#D55E00", "#000000", "#F0E442"]
SURFACE = "#ffffff"
INK = {
    "primary": "#0b0b0b",
    "secondary": "#52514e",
    "muted": "#898781",
    "grid": "#e1e0d9",
    "axis": "#c3c2b7",
}
OUT_OF_REFERENCE = "#882255"  # Paul Tol wine: outside the population set
CONTROL = "#898781"
DIVERGING = ["#184f95", "#3987e5", "#9ec5f4", "#f0efec", "#f4b4b3", "#e66767", "#a62b2b"]
# design-schematic stage colours: (fill, band, text)
STAGE = {
    "input": ("#f4f4f2", "#dddddd", "#333333"),
    "frequency": ("#eef2fa", "#bbccee", "#222255"),
    "predictor": ("#f2f6ea", "#ccddaa", "#225522"),
    "ranking": ("#fbfbee", "#eeeebb", "#666633"),
    "perturbation": ("#fff3f3", "#ffcccc", "#663333"),
}

MOCK_TEXT = "MOCK DATA — illustrative, not results"


def population_colors(populations: list[str]) -> dict[str, str]:
    """Fixed-order categorical assignment; more than eight entities is a design error."""
    if len(populations) > len(CATEGORICAL):
        raise ValueError(f"{len(populations)} populations exceed the {len(CATEGORICAL)}-slot palette")
    return {pop: CATEGORICAL[i] for i, pop in enumerate(populations)}


def apply() -> None:
    """SciencePlots 'science' + 'no-latex' (serif STIX text, inward ticks, four spines, no grid), plus size and colour overrides.
    The Okabe-Ito categorical palette below replaces SciencePlots' own cycle."""
    import scienceplots  # noqa: F401  (registers the 'science' styles)
    plt.style.use(["science", "no-latex"])
    plt.rcParams.update({
        "font.size": 7.5,
        "axes.titlesize": 8,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.5,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "legend.frameon": False,
        "lines.linewidth": 1.3,
        "lines.markersize": 4,
        "axes.prop_cycle": matplotlib.cycler(color=CATEGORICAL),
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })


def panel_label(ax, letter: str, x: float = -0.14, y: float = 1.06) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10, fontweight="bold",
            color=INK["primary"], va="bottom", ha="left")


def watermark(fig) -> None:
    fig.text(0.5, 0.5, MOCK_TEXT, rotation=24, ha="center", va="center", fontsize=30,
             color="#d03b3b", alpha=0.13, fontweight="bold", zorder=100)
    fig.text(0.995, -0.06, MOCK_TEXT, ha="right", va="top", fontsize=6.5, color="#d03b3b")


def save(fig, out_dir: Path, name: str, *, mock: bool) -> list[Path]:
    if mock:
        watermark(fig)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext, kwargs in (("png", {"dpi": 220}), ("pdf", {})):
        path = out_dir / f"{name}.{ext}"
        fig.savefig(path, bbox_inches="tight", **kwargs)
        paths.append(path)
    plt.close(fig)
    return paths
