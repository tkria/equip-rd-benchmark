#!/usr/bin/env python3
"""Draw the README graphics: the logo, its square icon, and the overview figure.

The logo is a ring of equal arcs, one per population colour, around the causal variant.

Colours are those of the paper's figures (src/equip_rd/figures/style_pub.py: the stage colours of Fig. 1). Every count
in the overview is read from data/, so the figure cannot disagree with the released files. SVG is written by hand so it
stays small and sharp on GitHub; PNG copies (for the social preview) are rendered with headless Chrome when available.

    uv run python tools/make_readme_graphics.py            # writes docs/img/
"""
from __future__ import annotations

import argparse
import math
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/img"
CHROME = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"

INK, MUTED, RULE = "#1a1a1a", "#5f6368", "#cfcfcb"
STAGE = {"input": ("#f1f1ef", "#3a3a3a"), "frequency": ("#e8eef8", "#284f8f"), "predictor": ("#e8f3ec", "#24653d"),
         "prioritisation": ("#fbf0dc", "#7d5200"), "varied": ("#f6eef3", "#6e1f4a")}
CAUSAL = "#c8372d"          # the red marker of the causal variant in Fig. 1
DOTS = ["#284f8f", "#24653d", "#7d5200", "#6e1f4a", "#8a8a8a"]


def svg(w: float, h: float, body: str, title: str) -> str:
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:g}" height="{h:g}" viewBox="0 0 {w:g} {h:g}" '
            f'role="img" aria-label="{title}"><title>{title}</title>{body}</svg>\n')


def text(x, y, s, size, *, weight="normal", fill=INK, anchor="start", style="", spacing=None):
    ls = f' letter-spacing="{spacing}"' if spacing is not None else ""
    st = f' font-style="{style}"' if style else ""
    return (f'<text x="{x:g}" y="{y:g}" font-family="{FONT}" font-size="{size:g}" font-weight="{weight}" fill="{fill}" '
            f'text-anchor="{anchor}"{ls}{st}>{s}</text>')


# ---------------------------------------------------------------------------------------------------------------- logo
# The mark is drawn on a 64 x 64 grid, in the population and stage colours of the paper's figures. The red dot is the
# causal variant, as in Fig. 1. The logo stands on a white plate, so it reads the same on light and on dark pages;
# a separate dark variant can be shown on a light page when the reader's system and page themes differ.


def mark(x: float, y: float, s: float) -> str:
    """A ring of equal arcs, one per population colour, around the causal variant: each is as close to it as the others."""
    k = s / 64
    r, gap, n = 23.0, 11.0, len(DOTS)
    out = []
    for i, c in enumerate(DOTS):
        a0, a1 = math.radians(i * 360 / n + gap / 2), math.radians((i + 1) * 360 / n - gap / 2)
        x0, y0 = x + (32 + r * math.sin(a0)) * k, y + (32 - r * math.cos(a0)) * k
        x1, y1 = x + (32 + r * math.sin(a1)) * k, y + (32 - r * math.cos(a1)) * k
        out.append(f'<path d="M{x0:.2f},{y0:.2f} A{r * k:g},{r * k:g} 0 0 1 {x1:.2f},{y1:.2f}" fill="none" '
                   f'stroke="{c}" stroke-width="{9.5 * k:g}"/>')
    out.append(f'<circle cx="{x + 32 * k:g}" cy="{y + 32 * k:g}" r="{6.5 * k:g}" fill="{CAUSAL}"/>')
    return "".join(out)


SUBTITLE = "ancestry benchmark for rare-disease variant prioritisation"


def wordmark(x: float, baseline: float, size: float) -> str:
    return (f'<text x="{x:g}" y="{baseline:g}" font-family="{FONT}" font-size="{size:g}" font-weight="700" fill="{INK}" '
            f'letter-spacing="{size / 80:g}">EQUIP<tspan fill="{STAGE["frequency"][1]}">-RD</tspan></text>')


def logo() -> str:
    body = (f'<rect width="452" height="108" rx="14" fill="#ffffff"/>' + mark(18, 22, 64) + wordmark(102, 64, 40)
            + text(103, 86, SUBTITLE, 12.2, fill=MUTED))
    return svg(452, 108, body, "EQUIP-RD")


def icon() -> str:
    body = f'<rect width="256" height="256" rx="48" fill="#ffffff"/>' + mark(48, 48, 160)
    return svg(256, 256, body, "EQUIP-RD")


def social() -> str:
    """1280 x 640 image for the repository's social preview."""
    body = (f'<rect width="1280" height="640" fill="#ffffff"/>' + mark(140, 200, 200) + wordmark(400, 320, 104)
            + text(404, 378, "An " + SUBTITLE, 29, fill=MUTED))
    return svg(1280, 640, body, "EQUIP-RD")


# ------------------------------------------------------------------------------------------------------------ overview

def box(x, y, w, h, fill, stroke="none", rx=10):
    return f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" rx="{rx}" fill="{fill}" stroke="{stroke}"/>'


def arrow(x1, y1, x2, y2, colour="#8a8a8a"):
    return (f'<line x1="{x1:g}" y1="{y1:g}" x2="{x2 - 6:g}" y2="{y2:g}" stroke="{colour}" stroke-width="1.6"/>'
            f'<path d="M{x2:g},{y2:g} l-8,-4.5 v9 z" fill="{colour}"/>')


def lines(x, y, rows, size=12.5, gap=17, **kw):
    return "".join(text(x, y + i * gap, r, size, **kw) for i, r in enumerate(rows))


def counts() -> dict:
    g = pd.read_csv(ROOT / "data/genomes.tsv", sep="\t", dtype=str)
    d = pd.read_csv(ROOT / "data/diseases.tsv", sep="\t", dtype=str)
    role = g.role.value_counts()
    return {"diseases": len(d), "genomes": len(g), "populations": g.population.nunique(),
            "in_ref": int(role.get("represented", 0) + role.get("comparison", 0)), "absent": int(role.get("absent", 0)),
            "controls": int(role.get("control", 0)), "cases": len(d) * len(g)}


def overview() -> str:
    c = counts()
    W, H = 1000, 430
    b = [box(0, 0, W, H, "#ffffff", rx=0)]
    # inputs
    fill, ink = STAGE["input"]
    b += [box(16, 24, 230, 250, fill),
          text(32, 52, "Benchmark data", 15, weight="700", fill=ink),
          lines(32, 80, [f"{c['diseases']} pathogenic variants,", "one per disease, with the", "disease's phenotype terms"]),
          text(32, 152, f"{c['genomes']} genomes, {c['populations']} populations", 12.5, weight="700"),
          ]
    for i, (n, label, col) in enumerate([(c["in_ref"], "in the reference database", "#1a1a1a"),
                                         (c["absent"], "absent from the database", "#6e1f4a"),
                                         (c["controls"], "controls, same dataset", "#8a8a8a")]):
        yy = 178 + i * 24
        b += [f'<circle cx="38" cy="{yy - 4}" r="5" fill="{col}"/>', text(52, yy, str(n), 12.5, weight="700"),
              text(80, yy, label, 12.5)]
    # simulated patient
    b += [arrow(246, 149, 272, 149),
          box(272, 74, 150, 150, fill),
          text(286, 100, "Simulated patient", 14, weight="700", fill=ink),
          lines(286, 126, ["variant placed in a", "real genome at the", "genotype its", "inheritance needs"], size=12),
          text(286, 208, f"{c['cases']:,} per condition", 11.5, fill=MUTED)]
    # three steps
    steps = [("frequency", "1", "Frequency filter", ["remove variants common", "in gnomAD v4.1 (1%)"],
              ["global AF, grpmax or FAF", "rule; reference size;", "a local panel"]),
             ("predictor", "2", "Variant effect", ["rank or cut off the", "candidates by score"],
              ["AlphaMissense, REVEL,", "BayesDel, ClinPred"]),
             ("prioritisation", "3", "Gene ranking", ["rank genes with the", "patient's phenotype"],
              ["Exomiser, LIRICAL,", "DeepRare"])]
    b.append(arrow(422, 149, 446, 149))
    for i, (kind, num, title, body, paper) in enumerate(steps):
        fill, ink = STAGE[kind]
        x = 446 + i * 186
        b += [box(x, 24, 166, 250, fill),
              f'<circle cx="{x + 24}" cy="50" r="12" fill="{ink}"/>',
              text(x + 24, 55, num, 13, weight="700", fill="#ffffff", anchor="middle"),
              text(x + 44, 55, title, 13.5, weight="700", fill=ink),
              lines(x + 16, 90, body, size=12),
              text(x + 16, 148, "in the paper", 11, weight="700", fill=ink),
              lines(x + 16, 166, paper, size=11.5, fill=MUTED, gap=16),
              f'<rect x="{x + 18}" y="226" width="130" height="30" rx="15" fill="#ffffff" stroke="{ink}" '
              f'stroke-dasharray="4 3"/>',
              text(x + 83, 246, "+ your method", 12.5, weight="700", fill=ink, anchor="middle")]
        if i < 2:
            b.append(arrow(x + 166, 149, x + 186, 149))
    # outcome band
    fill, ink = STAGE["varied"]
    b += [box(16, 292, 968, 118, fill),
          text(32, 320, "What you get", 14, weight="700", fill=ink),
          lines(32, 346, ["Recall of the causal gene at ranks 1, 5 and 10 in every population, and the",
                          "difference from the comparison group over the same diseases with a 95% interval",
                          "(equivalent when the interval lies within ± 0.10)."], size=12.5),
          text(600, 320, "Workflow", 14, weight="700", fill=ink)]
    cmds = [("build_cases.py", 122), ("your method", 104), ("score.py", 86)]
    xx = 600
    for i, (s, w) in enumerate(cmds):
        mono = "SFMono-Regular, Menlo, Consolas, monospace" if i != 1 else FONT
        b += [box(xx, 334, w, 28, "#ffffff", stroke=RULE, rx=6),
              f'<text x="{xx + w / 2:g}" y="352" font-family="{mono}" font-size="{11.5 if i != 1 else 12}" '
              f'fill="{INK}" text-anchor="middle"{" font-style=\"italic\"" if i == 1 else ""}>{s}</text>']
        if i < 2:
            b.append(arrow(xx + w, 348, xx + w + 22, 348))
        xx += w + 22
    b.append(lines(600, 384, ["scripts/ in this repository; compare with the paper's", "Exomiser, LIRICAL and DeepRare results in data/baselines"],
                   size=11.5, fill=MUTED, gap=15))
    return svg(W, H, "".join(b), "EQUIP-RD overview: benchmark data, simulated patients, three replaceable steps, scoring")


# ------------------------------------------------------------------------------------------------------------- output

def to_png(svg_path: Path, png_path: Path, w: int, h: int, scale: int = 2) -> bool:
    if not CHROME.is_file():
        return False
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / "page.html"
        page.write_text(f'<html><body style="margin:0"><img src="{svg_path.as_uri()}" width="{w}" height="{h}"></body></html>')
        subprocess.run([str(CHROME), "--headless", "--disable-gpu", "--hide-scrollbars", f"--window-size={w},{h}",
                        f"--force-device-scale-factor={scale}", f"--screenshot={png_path}", page.as_uri()],
                       capture_output=True)
    return png_path.is_file()


def main() -> int:
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    files = {"logo.svg": logo(), "icon.svg": icon(),
             "social-preview.svg": social(), "overview.svg": overview()}
    for name, s in files.items():
        (OUT / name).write_text(s)
    to_png(OUT / "social-preview.svg", OUT / "social-preview.png", 1280, 640, scale=1)
    to_png(OUT / "icon.svg", OUT / "icon.png", 256, 256, scale=2)
    to_png(OUT / "overview.svg", OUT / "overview.png", 1000, 430, scale=2)
    print("wrote", ", ".join(sorted(p.name for p in OUT.glob("*"))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
