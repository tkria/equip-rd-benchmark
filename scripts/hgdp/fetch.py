#!/usr/bin/env python3
"""Download what the HGDP rebuild needs into work/hgdp/downloads, and check every file against upstream.lock.json.

  - the HGDP statistically phased call set (Bergström et al. 2020; Wellcome Sanger Institute FTP), 6.3 GB
  - the GRCh38 reference used by the paper (1000 Genomes FTP), 3.3 GB
  - the slim gnomAD v4.1 exome tables of this release (one 1.6 GB archive on Zenodo; gnomAD data are CC0)

A file already present with the right checksum is kept, so you can place or link your own copies there first.
Downloads resume if interrupted (curl -C -).

    uv run python scripts/hgdp/fetch.py
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DL = ROOT / "work/hgdp/downloads"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def _get(url: str, dst: Path, digest: str) -> bool:
    print(f"fetch   {url}", flush=True)
    subprocess.run(["curl", "-fL", "-C", "-", "--retry", "5", "-o", str(dst), url], check=True)
    if sha256(dst) != digest:
        print(f"BAD     {dst.name}: checksum differs from upstream.lock.json", file=sys.stderr)
        return False
    return True


def main() -> int:
    lock = json.loads((ROOT / "upstream.lock.json").read_text())
    base = lock["zenodo_files_url"]
    entries = [f for f in lock["files"] if f.get("fetched_by") == "scripts/hgdp/fetch.py"]
    archives = {f["path"]: f for f in entries if "unpacks" in f}
    files = [f for f in entries if "unpacks" not in f]
    bad: list[str] = []
    unpacked: set[str] = set()
    for f in files:
        dst = DL / f["path"]
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists() and sha256(dst) == f["sha256"]:
            print(f"ok      {f['path']}")
            continue
        if "from_archive" in f:                      # the slim gnomAD tables: one Zenodo archive, unpacked once
            name = f["from_archive"]
            if name not in unpacked:
                a = archives[name]
                zpath = DL / name
                if not (zpath.exists() and sha256(zpath) == a["sha256"]):
                    if "://" not in base:
                        print(f"missing {name}: the Zenodo record is not set in upstream.lock.json; place the "
                              f"archive in {DL} instead", file=sys.stderr)
                        bad.append(name)
                        unpacked.add(name)
                        continue
                    if not _get(a["url"].replace("{zenodo_files_url}", base), zpath, a["sha256"]):
                        bad.append(name)
                        unpacked.add(name)
                        continue
                with zipfile.ZipFile(zpath) as z:
                    z.extractall(DL)
                unpacked.add(name)
            if dst.exists() and sha256(dst) == f["sha256"]:
                print(f"ok      {f['path']}")
            else:
                bad.append(f["path"])
            continue
        if not _get(f["url"], dst, f["sha256"]):
            bad.append(f["path"])
        else:
            print(f"ok      {f['path']}")
    for name in unpacked - set(bad):
        (DL / name).unlink(missing_ok=True)          # unpacked and checked: the archive is no longer needed
    if bad:
        print(f"{len(bad)} file(s) missing or wrong", file=sys.stderr)
        return 1
    print(f"all {len(files)} files present in {DL}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
