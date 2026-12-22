"""Read the rank of the causal gene from Exomiser and LIRICAL output, as the paper did.

Exomiser (TSV_VARIANT): the causal variant's row is found by chrom:pos:ref:alt, never by gene symbol (a gene match
would accept another variant in the same gene). Its gene rank is Exomiser's own `#RANK`, a dense rank over gene
scores. The variant rank is the worst position the causal variant can hold among the rows tied with it.
LIRICAL (TSV): ranked diseases; the gene rank is the rank of the first disease whose associated gene is the causal
gene (column 7, an NCBIGene identifier).

A causal gene that is not in the output has no rank (None), which the scorer counts as a miss for a case that was run.
Logic copied from research_code/src/equip_rd/ranking.py and research_code/scripts/it3/lirical_runs.py.
"""

from __future__ import annotations

import csv
from pathlib import Path


def _rank_value(row: dict) -> int | None:
    for column in ("GENE_RANK", "GENE_SCORE_RANK", "#RANK", "RANK"):
        value = row.get(column)
        if value is not None and str(value).strip().isdigit():
            return int(str(value).strip())
    return None


def exomiser_ranks(tsv: Path, causal_key: str) -> tuple[int | None, int | None, int]:
    """(gene_rank, variant_rank, rows in the output) of the causal variant in an Exomiser TSV_VARIANT file."""
    chrom, pos, ref, alt = causal_key.split(":")
    with Path(tsv).open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    match = None
    for row in rows:
        row_pos = row.get("START") or row.get("POS") or row.get("start")
        row_chrom = str(row.get("CONTIG") or row.get("#CHROM") or row.get("CHROM") or "")
        try:
            same_pos = int(row_pos) == int(pos)
        except (TypeError, ValueError):
            continue
        if (same_pos and row_chrom.removeprefix("chr") == chrom.removeprefix("chr")
                and str(row.get("REF") or "").upper() == ref.upper() and str(row.get("ALT") or "").upper() == alt.upper()):
            match = row
            break
    if match is None:
        return None, None, len(rows)
    gene_rank = _rank_value(match)
    if gene_rank is None:
        return None, None, len(rows)
    ranks = [r for r in (_rank_value(x) for x in rows) if r is not None]
    better = sum(r < gene_rank for r in ranks)
    tied = sum(r == gene_rank for r in ranks)
    return gene_rank, better + max(tied, 1), len(rows)


def lirical_gene_rank(tsv: Path, entrez: str) -> tuple[int | None, int]:
    """(rank of the first disease linked to `entrez` such as 'NCBIGene:1234', diseases in the output)."""
    best, n, header = None, 0, None
    with Path(tsv).open() as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = f
                continue
            n += 1
            if best is None and len(f) > 6 and f[6] == entrez:
                best = int(f[0].replace(",", ""))
    return best, n


def entrez_ids(hgnc_complete_set: Path) -> dict[str, str]:
    """Gene symbol -> 'NCBIGene:<id>' from the hgnc_complete_set.txt in LIRICAL's data directory."""
    out = {}
    with Path(hgnc_complete_set).open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("symbol") and row.get("entrez_id"):
                out[row["symbol"]] = f"NCBIGene:{row['entrez_id'].split('.')[0]}"
    return out
