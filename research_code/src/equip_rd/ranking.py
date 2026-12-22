"""Layer 4 — parsing Exomiser output and summarising causal-variant rank.

The quantity of interest is the rank of one known causal variant among the
candidates a background carries. Everything here is pure so the parsing and the
summary statistics can be tested without running a JVM.

Two things are deliberately explicit rather than inferred:

* a causal variant that Exomiser did not output has **no rank**, and is recorded
  as missing rather than as a large number. Substituting "worse than last" would
  invent a measurement.
* recall@k counts only cases where the causal variant was ranked at or above k,
  so a missing rank never contributes to recall.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from typing import Any, Iterable, Mapping, Sequence


@dataclass(frozen=True)
class CausalRank:
    """Where the causal variant landed for one case under one configuration.

    A note on what Exomiser's ``#RANK`` column actually is, because reading it as a
    variant rank overstates the result. It is a **dense rank over gene combined
    scores**: every variant in a gene carries its gene's rank, and genes with equal
    scores share one. Measured on one chr21 case: 150 output rows, 66 distinct
    genes, maximum rank 30, and four ranks spanning more than one gene. Rank 1 held
    two variants — the causal one and a second variant in the same gene.

    So "the causal variant has rank 1" means "its gene is in the top-scoring
    group", not "it is the single top-ranked variant". Both readings are recorded:

    * ``gene_rank`` is Exomiser's ``#RANK`` verbatim;
    * ``n_tied_at_gene_rank`` is how many output variants share it;
    * ``variant_rank_best`` / ``variant_rank_worst`` bound where the causal variant
      sits once ties are made explicit.

    ``variant_rank`` is the **worst-case** bound. A benchmark should not flatter
    itself by assuming the causal variant wins every tie it is in.
    """

    background_id: str
    configuration_id: str
    found: bool
    variant_rank: int | None = None
    gene_rank: int | None = None
    n_tied_at_gene_rank: int = 0
    variant_rank_best: int | None = None
    variant_rank_worst: int | None = None
    exomiser_score: float | None = None
    phenotype_score: float | None = None
    variant_score: float | None = None
    n_variants_ranked: int = 0
    whitelisted: bool | None = None
    acmg: str | None = None
    gene_symbol: str | None = None

    @property
    def rank_for_recall(self) -> int | None:
        return self.variant_rank if self.found else None


def _number(value: Any) -> float | None:
    if value in (None, "", ".", "NA", "n/a"):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_variants_tsv(
    rows: Iterable[Mapping[str, str]], causal_key: str
) -> tuple[dict[str, Any] | None, int]:
    """Find the causal variant in Exomiser's TSV_VARIANT output.

    Matching is on the normalized ``chrom:pos:ref:alt`` key rather than on gene
    symbol: a gene-level match would silently accept a different variant in the
    same gene, which is precisely the confusion this benchmark must not make.
    """
    chrom, pos, ref, alt = causal_key.split(":")
    target_pos = int(pos)
    match: dict[str, Any] | None = None
    total = 0
    for row in rows:
        total += 1
        row_chrom = str(row.get("CONTIG") or row.get("#CHROM") or row.get("CHROM") or "")
        row_pos = row.get("START") or row.get("POS") or row.get("start")
        row_ref = str(row.get("REF") or row.get("ref") or "")
        row_alt = str(row.get("ALT") or row.get("alt") or "")
        if not row_pos:
            continue
        try:
            same_pos = int(row_pos) == target_pos
        except ValueError:
            continue
        same_contig = row_chrom.removeprefix("chr") == chrom.removeprefix("chr")
        if same_pos and same_contig and row_ref.upper() == ref.upper() and row_alt.upper() == alt.upper():
            if match is None:
                match = dict(row)
                match["_rank_by_order"] = total
    return match, total


def _rank_value(row: Mapping[str, str]) -> int | None:
    for column in ("GENE_RANK", "GENE_SCORE_RANK", "#RANK", "RANK"):
        value = row.get(column)
        if value is not None and str(value).strip().isdigit():
            return int(str(value).strip())
    return None


def rank_from_row(row: Mapping[str, str], fallback_rank: int) -> tuple[int | None, int | None]:
    """Variant and gene rank, preferring Exomiser's own rank columns.

    ``#RANK`` is reported as the **gene** rank, which is what it is. Exomiser 15.1.0
    emits no per-variant rank column, so without the surrounding rows the variant
    rank can only fall back to row order.
    """
    gene_rank = _rank_value(row)
    variant_rank = None
    for column in ("VARIANT_RANK",):
        value = row.get(column)
        if value is not None and str(value).strip().isdigit():
            variant_rank = int(str(value).strip())
            break
    if variant_rank is None:
        variant_rank = fallback_rank
    return variant_rank, gene_rank


def rank_bounds(
    rows: Sequence[Mapping[str, str]], match: Mapping[str, str]
) -> tuple[int, int | None, int | None]:
    """``(n_tied, best, worst)`` for the matched row under Exomiser's dense rank.

    Ties are real and must be visible: a causal variant sharing rank 1 with a
    background variant in the same gene has not been uniquely identified, and
    reporting a bare "1" would claim it had been.
    """
    value = _rank_value(match)
    if value is None:
        return 0, None, None
    better = 0
    tied = 0
    for row in rows:
        other = _rank_value(row)
        if other is None:
            continue
        if other < value:
            better += 1
        elif other == value:
            tied += 1
    return tied, better + 1, better + max(tied, 1)


def read_exomiser_variants_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def causal_rank_from_output(
    tsv: Path | None, causal_key: str, background_id: str, configuration_id: str
) -> CausalRank:
    if tsv is None or not tsv.is_file():
        return CausalRank(background_id, configuration_id, found=False)
    rows = read_exomiser_variants_tsv(tsv)
    match, total = parse_variants_tsv(rows, causal_key)
    if match is None:
        return CausalRank(background_id, configuration_id, found=False, n_variants_ranked=total)
    _, gene_rank = rank_from_row(match, match["_rank_by_order"])
    n_tied, best, worst = rank_bounds(rows, match)
    return CausalRank(
        background_id=background_id,
        configuration_id=configuration_id,
        found=True,
        # Worst case: the conservative reading of a tie. See CausalRank's docstring.
        variant_rank=worst if worst is not None else match["_rank_by_order"],
        gene_rank=gene_rank,
        n_tied_at_gene_rank=n_tied,
        variant_rank_best=best,
        variant_rank_worst=worst,
        exomiser_score=_number(match.get("EXOMISER_VARIANT_SCORE") or match.get("COMBINED_SCORE")),
        phenotype_score=_number(match.get("EXOMISER_GENE_PHENO_SCORE") or match.get("PHENO_SCORE")),
        variant_score=_number(
            match.get("EXOMISER_GENE_VARIANT_SCORE") or match.get("VARIANT_SCORE")
        ),
        n_variants_ranked=total,
        # Carried through so the leakage state of the ranked variant is visible
        # in the results table, not only in a separate gate report.
        whitelisted=(str(match.get("WHITELIST_VARIANT", "")).strip() == "1")
        if "WHITELIST_VARIANT" in match else None,
        acmg=match.get("EXOMISER_ACMG_CLASSIFICATION") or None,
        gene_symbol=match.get("GENE_SYMBOL") or None,
    )


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------


def recall_at(ranks: Sequence[CausalRank], k: int) -> float | None:
    """Share of cases whose causal variant ranked at or above ``k``.

    A case whose causal variant was never output counts as a miss, not as
    missing data: the pipeline was asked to find it and did not.
    """
    if not ranks:
        return None
    hits = sum(
        1 for r in ranks if r.found and r.variant_rank is not None and r.variant_rank <= k
    )
    return hits / len(ranks)


@dataclass(frozen=True)
class GroupSummary:
    group: str
    configuration_id: str
    n_cases: int
    n_found: int
    median_rank: float | None
    rank_min: int | None
    rank_max: int | None
    rank_q1: float | None
    rank_q3: float | None
    recall_at_1: float | None
    recall_at_5: float | None
    recall_at_10: float | None


def _percentile(ordered: Sequence[int], fraction: float) -> float:
    """Linear-interpolation percentile.

    The convention numpy and R use by default, so a reader recomputing the IQR
    from the published per-case ranks gets the same number rather than one of
    the several defensible alternatives.
    """
    if len(ordered) == 1:
        return float(ordered[0])
    position = fraction * (len(ordered) - 1)
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    weight = position - lower
    return ordered[lower] * (1 - weight) + ordered[upper] * weight


def _quartiles(values: Sequence[int]) -> tuple[float | None, float | None]:
    if not values:
        return None, None
    ordered = sorted(values)
    return _percentile(ordered, 0.25), _percentile(ordered, 0.75)


def summarise(
    ranks: Sequence[CausalRank], group_of: Mapping[str, str]
) -> list[GroupSummary]:
    """Per group and configuration, with the spread reported alongside the median.

    With five backgrounds per group a median alone hides everything that matters,
    so the range and quartiles travel with it.
    """
    grouped: dict[tuple[str, str], list[CausalRank]] = {}
    for rank in ranks:
        key = (group_of[rank.background_id], rank.configuration_id)
        grouped.setdefault(key, []).append(rank)

    summaries = []
    for (group, configuration), items in sorted(grouped.items()):
        found = [r.variant_rank for r in items if r.found and r.variant_rank is not None]
        q1, q3 = _quartiles(found)
        summaries.append(
            GroupSummary(
                group=group,
                configuration_id=configuration,
                n_cases=len(items),
                n_found=len(found),
                median_rank=median(found) if found else None,
                rank_min=min(found) if found else None,
                rank_max=max(found) if found else None,
                rank_q1=q1,
                rank_q3=q3,
                recall_at_1=recall_at(items, 1),
                recall_at_5=recall_at(items, 5),
                recall_at_10=recall_at(items, 10),
            )
        )
    return summaries
