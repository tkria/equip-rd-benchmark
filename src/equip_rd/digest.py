"""Order-free checksums of one genome's variants and frequency decisions.

Used by tools/import_from_research_repo.py to record what an HGDP rebuild must reproduce
(data/hgdp/expected_rebuild.tsv) and by scripts/hgdp/check_rebuild.py to check it.
"""

from __future__ import annotations

import hashlib

import pandas as pd


def snv_digest(lines: list[str]) -> str:
    """sha256 of a genome file's SNV lines (chrom pos id ref alt gt, newline-terminated, file order)."""
    return hashlib.sha256("".join(lines).encode()).hexdigest()


def frequency_digest(f: pd.DataFrame) -> str:
    """sha256 of one genome's frequency rows, sorted, with af written as repr(float) and missing as ''."""
    f = f.sort_values(["chrom", "pos", "ref", "alt", "rule", "lso"])
    lines = (f.chrom.astype(str) + "\t" + f.pos.astype(str) + "\t" + f.ref.astype(str) + "\t" + f.alt.astype(str) + "\t"
             + f.alt_count.astype(str) + "\t" + f.rule.astype(str) + "\t" + f.lso.astype(str) + "\t" + f.status.astype(str)
             + "\t" + f.action.astype(str) + "\t" + f.af.map(lambda v: "" if pd.isna(v) else repr(float(v))))
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()
