"""Layer 3 — counterfactual pseudo-patients as GA4GH phenopackets.

Fifteen cases that share a disease, an inheritance model, a causal variant and a
phenotype profile, and differ only in genomic background. The value of the
design is entirely in that "only", so the identity of the held-constant fields
is computed and asserted here rather than trusted.

Pure functions: the phenotype profile and the phenopacket are built from data
structures, so both can be tested without ontologies or VCFs.
"""

from __future__ import annotations

import hashlib
import json
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

PHENOTYPIC_ABNORMALITY = "HP:0000118"

# Inheritance terms are modelled explicitly by the interpretation. A ranker
# handed "Autosomal dominant inheritance" as a phenotypic observation would be
# scored on a term no clinician enters as an observed feature.
INHERITANCE_TERMS = frozenset(
    {
        "HP:0000005",  # Mode of inheritance
        "HP:0000006",  # Autosomal dominant inheritance
        "HP:0000007",  # Autosomal recessive inheritance
        "HP:0001417",  # X-linked inheritance
        "HP:0001419",  # X-linked recessive inheritance
        "HP:0001423",  # X-linked dominant inheritance
        "HP:0001427",  # Mitochondrial inheritance
        "HP:0001450",  # Y-linked inheritance
        "HP:0010982",  # Polygenic inheritance
        "HP:0003743",  # Genetic anticipation
        "HP:0003745",  # Sporadic
    }
)


class CaseError(ValueError):
    """Raised when a case set violates the counterfactual design."""


@dataclass(frozen=True)
class PhenotypeProfile:
    """The HPO terms presented for a case."""

    profile_id: str
    disease_id: str
    terms: tuple[str, ...]
    construction: str
    source: str

    def __post_init__(self) -> None:
        if not self.terms:
            raise CaseError(f"phenotype profile {self.profile_id!r} has no terms")
        if len(set(self.terms)) != len(self.terms):
            raise CaseError(f"phenotype profile {self.profile_id!r} has duplicate terms")
        leaked = sorted(set(self.terms) & INHERITANCE_TERMS)
        if leaked:
            raise CaseError(
                f"inheritance term(s) {leaked} leaked into the phenotype profile; "
                "inheritance is modelled by the interpretation, not as an observation"
            )

    @property
    def fingerprint(self) -> str:
        return hashlib.sha256(",".join(self.terms).encode("utf-8")).hexdigest()[:16]


@dataclass(frozen=True)
class HpoOntology:
    """The parts of HPO the sampled construction needs: direct is_a parents and the
    sorted Phenotypic-abnormality subtree (HP:0000118 descendants, obsolete terms excluded)."""

    parents: Mapping[str, tuple[str, ...]]
    abnormality_pool: tuple[str, ...]


def load_hpo_ontology(path: Path | str) -> HpoOntology:
    graph = json.loads(Path(path).read_text(encoding="utf-8"))["graphs"][0]

    def cid(uri: str) -> str:
        return uri.rsplit("/", 1)[-1].replace("_", ":")

    obsolete = {cid(n["id"]) for n in graph["nodes"] if n.get("meta", {}).get("deprecated")}
    parents: dict[str, set[str]] = {}
    children: dict[str, set[str]] = {}
    for e in graph["edges"]:
        if e.get("pred") != "is_a":
            continue
        sub, obj = cid(e["sub"]), cid(e["obj"])
        if not (sub.startswith("HP:") and obj.startswith("HP:")):
            continue
        parents.setdefault(sub, set()).add(obj)
        children.setdefault(obj, set()).add(sub)
    pool, stack = set(), [PHENOTYPIC_ABNORMALITY]
    while stack:
        for child in children.get(stack.pop(), ()):
            if child not in pool:
                pool.add(child)
                stack.append(child)
    pool -= obsolete
    return HpoOntology(
        parents={k: tuple(sorted(v - obsolete)) for k, v in parents.items()},
        abnormality_pool=tuple(sorted(pool)),
    )


def sampled_scrambled_terms(
    ordered_terms: Sequence[str], *, n_terms: int, scramble_factor: float, seed: int,
    ontology: HpoOntology,
) -> tuple[str, ...]:
    """Sample ``n_terms`` curated terms uniformly, then apply the PhEval HpoRandomiser scramble.

    PhEval (pheval.prepare.create_noisy_phenopackets): s = round(n * factor) (s = 1 when n == 1);
    keep n - s terms, replace the other s by one uniformly chosen direct parent (the term itself
    if it has none), and add s terms drawn uniformly from the sorted Phenotypic-abnormality
    subtree. Every draw comes from one ``random.Random(seed)``, so the profile is reproducible.
    """
    rng = random.Random(seed)
    k = min(int(n_terms), len(ordered_terms))
    sample = sorted(rng.sample(list(ordered_terms), k))
    s = 1 if k == 1 else int(round(k * scramble_factor))
    retained = sorted(rng.sample(sample, k - s)) if k > 1 else list(sample)
    remaining = [t for t in sample if t not in set(retained)] if k > 1 else []
    converted = []
    for term in remaining:
        ps = ontology.parents.get(term, ())
        converted.append(rng.choice(ps) if ps else term)
    noise = rng.sample(list(ontology.abnormality_pool), s)
    return tuple(sorted(set(retained) | set(converted) | set(noise)))


def profile_seed(seed_key: str, base_seed: int) -> int:
    """Per-disease seed: identical for every background of a disease, by construction."""
    return int(hashlib.sha256(f"{seed_key}:{base_seed}".encode()).hexdigest()[:16], 16)


def build_profile(
    hpoa_rows: Iterable[Mapping[str, str]],
    disease_id: str,
    config: Mapping[str, Any],
    *,
    ontology: HpoOntology | None = None,
    seed_key: str | None = None,
) -> PhenotypeProfile:
    """Construct the phenotype profile from curated disease annotations.

    ``all_curated_terms`` is the frozen primary construction: every curated
    phenotypic-abnormality term for the disease. ``first_n_by_hpo_id`` exists so
    reduced profiles can be added as a sensitivity condition; it takes the first
    ``n_terms`` by sorted HPO identifier, which is deterministic and independent
    of any result.
    """
    aspect = config.get("aspect", "P")
    exclude_negated = bool(config.get("exclude_negated", True))
    terms: set[str] = set()
    for row in hpoa_rows:
        if row.get("database_id") != disease_id:
            continue
        if exclude_negated and row.get("qualifier") == "NOT":
            continue
        if row.get("aspect") != aspect:
            continue
        terms.add(row["hpo_id"])

    if config.get("exclude_inheritance_terms", True):
        terms -= INHERITANCE_TERMS

    order = config.get("order", "sorted_by_hpo_id")
    if order != "sorted_by_hpo_id":
        raise CaseError(f"unsupported phenotype ordering: {order!r}")
    ordered = tuple(sorted(terms))

    construction = config.get("construction", "all_curated_terms")
    if construction == "all_curated_terms":
        selected = ordered
    elif construction == "first_n_by_hpo_id":
        n = config.get("n_terms")
        if not n:
            raise CaseError("construction 'first_n_by_hpo_id' requires n_terms")
        if len(ordered) < int(n):
            raise CaseError(f"disease {disease_id} has {len(ordered)} terms, {n} requested")
        selected = ordered[: int(n)]
    elif construction == "sampled_scrambled_v1":
        if ontology is None or not seed_key:
            raise CaseError("construction 'sampled_scrambled_v1' requires the HPO ontology and a seed key")
        selected = sampled_scrambled_terms(
            ordered, n_terms=int(config["n_terms"]), scramble_factor=float(config["scramble_factor"]),
            seed=profile_seed(seed_key, int(config["base_seed"])), ontology=ontology)
        selected = tuple(t for t in selected if t not in INHERITANCE_TERMS)
    else:
        raise CaseError(f"unsupported phenotype construction: {construction!r}")

    return PhenotypeProfile(
        profile_id=str(config["profile_id"]),
        disease_id=disease_id,
        terms=selected,
        construction=construction,
        source=str(config.get("source", "hpoa")),
    )


# ---------------------------------------------------------------------------
# Phenopacket assembly
# ---------------------------------------------------------------------------


def build_phenopacket(
    *,
    case_id: str,
    background_id: str,
    profile: PhenotypeProfile,
    disease_name: str,
    causal: Mapping[str, str],
    allelic_state: Mapping[str, str],
    interpretation: Mapping[str, Any],
    subject_sex: str,
    hpo_labels: Mapping[str, str],
    genome_build: str,
    schema_version: str,
    created: str,
    resources: Sequence[Mapping[str, str]],
) -> dict[str, Any]:
    """Assemble one GA4GH phenopacket.

    Only ``case_id``, ``background_id`` and the subject identifier vary between
    the cases in a set; everything else is supplied identically by the caller so
    that the resulting packets differ in exactly those fields.
    """
    chrom, pos, ref, alt = causal["variant_key"].split(":")
    return {
        "id": case_id,
        "subject": {"id": case_id, "sex": subject_sex},
        "phenotypicFeatures": [
            {"type": {"id": term, "label": hpo_labels.get(term, "")}}
            for term in profile.terms
        ],
        "interpretations": [
            {
                "id": f"{case_id}-interpretation",
                "progressStatus": interpretation["progress_status"],
                "diagnosis": {
                    "disease": {"id": profile.disease_id, "label": disease_name},
                    "genomicInterpretations": [
                        {
                            "subjectOrBiosampleId": case_id,
                            "interpretationStatus": interpretation["interpretation_status"],
                            "variantInterpretation": {
                                "acmgPathogenicityClassification": interpretation[
                                    "acmg_classification"
                                ],
                                "variationDescriptor": {
                                    "id": causal["causal_variant_id"],
                                    "geneContext": {"symbol": causal.get("gene", "")},
                                    "vcfRecord": {
                                        "genomeAssembly": genome_build,
                                        "chrom": chrom,
                                        "pos": pos,
                                        "ref": ref,
                                        "alt": alt,
                                    },
                                    "allelicState": {
                                        "id": allelic_state["id"],
                                        "label": allelic_state["label"],
                                    },
                                    "moleculeContext": "genomic",
                                },
                            },
                        }
                    ],
                },
            }
        ],
        "diseases": [{"term": {"id": profile.disease_id, "label": disease_name}}],
        "metaData": {
            "created": created,
            "createdBy": "EQUIP-RD scripts/build_cases.py",
            "phenopacketSchemaVersion": schema_version,
            "resources": list(resources),
        },
    }


# ---------------------------------------------------------------------------
# Counterfactual identity
# ---------------------------------------------------------------------------


def invariant_projection(phenopacket: Mapping[str, Any]) -> dict[str, Any]:
    """Everything a case is supposed to share with its counterfactual siblings.

    Read back out of the assembled phenopacket rather than from the inputs that
    built it: a bug in assembly is exactly what this is meant to catch, and
    checking the inputs against themselves would catch nothing.
    """
    interpretation = phenopacket["interpretations"][0]
    diagnosis = interpretation["diagnosis"]
    genomic = diagnosis["genomicInterpretations"][0]
    descriptor = genomic["variantInterpretation"]["variationDescriptor"]
    vcf = descriptor["vcfRecord"]
    return {
        "disease_id": diagnosis["disease"]["id"],
        "disease_name": diagnosis["disease"]["label"],
        "hpo_profile": [f["type"]["id"] for f in phenopacket["phenotypicFeatures"]],
        "causal_variant": f"{vcf['chrom']}:{vcf['pos']}:{vcf['ref']}:{vcf['alt']}",
        "genome_assembly": vcf["genomeAssembly"],
        "allelic_state_id": descriptor["allelicState"]["id"],
        "acmg_classification": genomic["variantInterpretation"][
            "acmgPathogenicityClassification"
        ],
        "interpretation_status": genomic["interpretationStatus"],
        "progress_status": interpretation["progressStatus"],
        "subject_sex": phenopacket["subject"]["sex"],
    }


def fingerprint(projection: Mapping[str, Any]) -> str:
    return hashlib.sha256(
        json.dumps(projection, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def validate_case_set(
    cases: Sequence[tuple[str, Mapping[str, Any]]],
    expected_n: int,
) -> list[dict[str, Any]]:
    """Check that the cases differ only in genomic background.

    ``cases`` is a sequence of ``(background_id, phenopacket)``.
    """
    checks: list[dict[str, Any]] = []

    def check(name: str, passed: bool, detail: str, **facts: Any) -> None:
        checks.append({"check": name, "passed": bool(passed), "detail": detail, **facts})

    check(
        "case_count",
        len(cases) == expected_n,
        f"{len(cases)} case(s), expected {expected_n}",
        n_cases=len(cases),
    )

    projections = {background: invariant_projection(packet) for background, packet in cases}
    fingerprints = {background: fingerprint(p) for background, p in projections.items()}
    distinct = sorted(set(fingerprints.values()))
    check(
        "held_constant_fields_identical",
        len(distinct) == 1,
        f"{len(distinct)} distinct invariant fingerprint(s) across {len(cases)} cases",
        fingerprint=distinct[0] if distinct else None,
        n_distinct=len(distinct),
    )

    if len(distinct) > 1:
        # Name the offending fields so the failure is actionable rather than a
        # bare hash mismatch.
        reference = next(iter(projections.values()))
        differing = sorted(
            {
                field
                for projection in projections.values()
                for field in reference
                if projection[field] != reference[field]
            }
        )
        check("differing_fields", False, f"fields that differ: {differing}", fields=differing)

    subject_ids = [packet["subject"]["id"] for _, packet in cases]
    check(
        "subject_ids_unique",
        len(set(subject_ids)) == len(subject_ids),
        f"{len(set(subject_ids))} distinct subject id(s) for {len(subject_ids)} case(s)",
    )

    backgrounds = [background for background, _ in cases]
    check(
        "backgrounds_unique",
        len(set(backgrounds)) == len(backgrounds),
        f"{len(set(backgrounds))} distinct background(s) for {len(backgrounds)} case(s)",
    )

    profile_sizes = {len(p["hpo_profile"]) for p in projections.values()}
    check(
        "phenotype_profile_size",
        len(profile_sizes) == 1 and profile_sizes != {0},
        f"HPO profile size(s): {sorted(profile_sizes)}",
        n_terms=sorted(profile_sizes)[0] if profile_sizes else 0,
    )

    leaked = sorted(
        {
            term
            for projection in projections.values()
            for term in projection["hpo_profile"]
            if term in INHERITANCE_TERMS
        }
    )
    check(
        "no_inheritance_terms_in_phenotype",
        not leaked,
        f"inheritance term(s) present as phenotype: {leaked}" if leaked else
        "no inheritance terms among the phenotypic features",
        leaked=leaked,
    )
    return checks
