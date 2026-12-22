#!/usr/bin/env python3
"""Pack the slim gnomAD tables for Zenodo: README.txt and gnomad_slim/ (44 files and SHA256SUMS) in one zip.

Entries are stored uncompressed (the tables are already bgzipped), in name order, with a fixed timestamp, so the same
inputs always give the same archive. Prints the archive's size and SHA-256 for upstream.lock.json.

    uv run python tools/make_zenodo_archive.py --assets ../equip-rd-benchmark-assets
"""
from __future__ import annotations

import argparse
import hashlib
import zipfile
from pathlib import Path

NAME = "equip-rd-benchmark_gnomad-v4.1-slim_v1.0.0.zip"
STAMP = (2026, 12, 8, 8, 0, 0)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--assets", required=True, help="folder holding README.txt and gnomad_slim/")
    ap.add_argument("--out", default=None, help=f"default: <assets>/zenodo/{NAME}")
    a = ap.parse_args()
    assets = Path(a.assets)
    out = Path(a.out) if a.out else assets / "zenodo" / NAME
    members = [assets / "README.txt"] + sorted((assets / "gnomad_slim").iterdir())
    members = [m for m in members if m.is_file() and not m.name.startswith(".")]
    if len(members) != 46:
        raise SystemExit(f"expected README.txt and 45 files in gnomad_slim/, found {len(members)} files")
    out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_STORED) as z:
        for m in members:
            info = zipfile.ZipInfo(m.relative_to(assets).as_posix(), date_time=STAMP)
            info.external_attr = 0o644 << 16
            with m.open("rb") as src, z.open(info, "w", force_zip64=True) as dst:
                while chunk := src.read(1 << 24):
                    dst.write(chunk)
    h = hashlib.sha256()
    with out.open("rb") as f:
        while chunk := f.read(1 << 24):
            h.update(chunk)
    print(f"{out}\nbytes {out.stat().st_size}\nsha256 {h.hexdigest()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
