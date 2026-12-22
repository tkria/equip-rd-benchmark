"""Variant identity and contig-name harmonisation.

Every resource in the POC must be reduced to the same variant key before any
cross-resource comparison. The key is defined in ``configs/poc.yaml`` under
``variants.normalization`` and is deliberately simple: a normalized, biallelic,
GRCh38, chr-prefixed ``chrom:pos:ref:alt`` string.

Normalization itself (multiallelic splitting, left-alignment, trimming and REF
checking against the reference FASTA) is performed by ``bcftools norm``; this
module covers the parts that must be identical in Python and in the shell
pipelines, plus the checks that catch harmonisation failures.
"""

from __future__ import annotations

from dataclasses import dataclass

ACGT = frozenset("ACGT")

# Contig-name styles seen across the POC's resources.
#   ucsc     chr1 .. chr22, chrX, chrY, chrM   (1kGP 30x panel, gnomAD v4.1)
#   ensembl  1 .. 22, X, Y, MT                 (ClinVar VCF, Ensembl GTF/GFF)
_ENSEMBL_TO_UCSC_SPECIAL = {"MT": "chrM"}
_UCSC_TO_ENSEMBL_SPECIAL = {"chrM": "MT"}


class ContigNamingError(ValueError):
    """Raised when a contig name cannot be harmonised."""


def to_ucsc_contig(contig: str) -> str:
    """Return the chr-prefixed form of a contig name."""
    name = contig.strip()
    if not name:
        raise ContigNamingError("empty contig name")
    if name.startswith("chr"):
        return name
    if name in _ENSEMBL_TO_UCSC_SPECIAL:
        return _ENSEMBL_TO_UCSC_SPECIAL[name]
    return f"chr{name}"


def to_ensembl_contig(contig: str) -> str:
    """Return the unprefixed form of a contig name."""
    name = contig.strip()
    if not name:
        raise ContigNamingError("empty contig name")
    if name in _UCSC_TO_ENSEMBL_SPECIAL:
        return _UCSC_TO_ENSEMBL_SPECIAL[name]
    if name.startswith("chr"):
        return name[3:]
    return name


def is_snv(ref: str, alt: str) -> bool:
    """True for a single-nucleotide substitution over unambiguous bases.

    Rejects symbolic and structural alleles (``*``, ``<CN0>``, ``.``), indels,
    MNVs, ambiguity codes and no-change records.
    """
    if len(ref) != 1 or len(alt) != 1:
        return False
    ref_upper, alt_upper = ref.upper(), alt.upper()
    if ref_upper not in ACGT or alt_upper not in ACGT:
        return False
    return ref_upper != alt_upper


def variant_key(chrom: str, pos: int, ref: str, alt: str) -> str:
    """Canonical variant identifier: chr-prefixed, 1-based, uppercase alleles."""
    if pos < 1:
        raise ValueError(f"POS must be 1-based and positive, got {pos}")
    if not ref or not alt:
        raise ValueError("REF and ALT must be non-empty")
    return f"{to_ucsc_contig(chrom)}:{pos}:{ref.upper()}:{alt.upper()}"


@dataclass(frozen=True)
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str

    @classmethod
    def from_key(cls, key: str) -> "Variant":
        parts = key.split(":")
        if len(parts) != 4:
            raise ValueError(f"Malformed variant key: {key!r}")
        chrom, pos, ref, alt = parts
        return cls(to_ucsc_contig(chrom), int(pos), ref.upper(), alt.upper())

    @property
    def key(self) -> str:
        return variant_key(self.chrom, self.pos, self.ref, self.alt)

    @property
    def is_snv(self) -> bool:
        return is_snv(self.ref, self.alt)
