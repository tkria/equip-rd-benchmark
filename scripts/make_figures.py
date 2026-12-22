#!/usr/bin/env python3
"""Render the paper's figures (Figs 1-3 and S1-S4) from data/source_data.

Each table is checked against its contract before drawing. Output: PNG (600 dpi), PDF and SVG per figure.

    uv run python scripts/make_figures.py --out work/figures
"""

from __future__ import annotations

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.config import iteration3, iteration4  # noqa: E402
from equip_rd.figures import contracts, panels_it5, panels_it5_supp, style_pub  # noqa: E402
from equip_rd.names import FIGURES, ORIGINAL  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--source-data", default=str(ROOT / "data/source_data"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    src, out = Path(a.source_data), Path(a.out)
    cfg, cfg4 = iteration3(), iteration4()
    style_pub.apply()
    figures = {k: v for k, v in {**panels_it5.FIGURES_IT5, **panels_it5_supp.FIGURES_IT5_SUPP}.items() if k in FIGURES}
    written = []
    with tempfile.TemporaryDirectory() as tmp:
        for internal in {t for _, tables in figures.values() for t in tables}:   # plain names -> the figure code's names
            shutil.copyfile(src / f"{ORIGINAL[internal]}.tsv", Path(tmp) / f"{internal}.tsv")
        for name, (fn, tables) in figures.items():
            written += style_pub.save(fn(contracts.load(Path(tmp), tables, cfg), cfg, cfg4), out, FIGURES[name], mock=False)
    print(f"{len(written)} files in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
