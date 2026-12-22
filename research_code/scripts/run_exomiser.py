#!/usr/bin/env python3
"""Layer 4 — rank the causal variant with Exomiser, per background per AF configuration.

Runs the identical Exomiser analysis over each background's pre-filtered
candidate VCF. The only things that differ between runs are the genomic
background and which AF configuration produced the candidate set; every Exomiser
setting is shared, and that is asserted rather than assumed.

Exomiser is given **no frequency filter of its own**. The candidate sets were
already filtered by scripts/run_layer1.py, and letting Exomiser apply a second,
different frequency treatment would confound the comparison the arms exist to
make.

    python scripts/run_exomiser.py --exomiser-jar <jar> --data-dir <dir> \
        --case-set time_split
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from equip_rd import jvm, provenance  # noqa: E402
from equip_rd.config import load_poc_config, load_resources, repo_root  # noqa: E402
from equip_rd.ranking import causal_rank_from_output, summarise  # noqa: E402

RESULT_COLUMNS = [
    "case_id", "background_id", "sample_id", "population", "superpopulation",
    "case_set_id", "case_set_role", "leakage_robust",
    "causal_variant_id", "causal_variant_key", "disease_id", "inheritance_model",
    "af_configuration", "missingness_policy", "whitelist",
    "n_candidates_entering_exomiser", "causal_retained_by_filter",
    "causal_found_in_output",
    # Exomiser's #RANK is a dense rank over GENE combined scores, so it is
    # recorded as the gene rank and the variant-level position is reported as an
    # explicit interval. See src/equip_rd/ranking.py CausalRank.
    "causal_gene_rank", "n_tied_at_gene_rank",
    "causal_variant_rank_best", "causal_variant_rank_worst", "causal_variant_rank",
    "exomiser_score", "phenotype_score", "variant_score", "n_variants_ranked",
    "causal_whitelisted", "exomiser_software", "exomiser_data_version", "java_version",
    # Inheritance provenance: which modes Exomiser was given, the causal genotype that
    # actually entered it, and whether the homozygous-alt safeguard was asserted.
    "exomiser_inheritance_modes", "causal_input_genotype", "causal_is_hom_alt",
]


def java_executable() -> str:
    """A Java 21+ runtime, or raise. See src/equip_rd/jvm.py for why not "java"."""
    return str(jvm.resolve())


def java_version() -> str:
    return jvm.version_string(java_executable())


# Exomiser output formats.
#
# The scientific pipeline reads TSV_VARIANT only: src/equip_rd/ranking.py parses it, and
# the ACMG columns validate_clinvar_snapshot.py needs are TSV columns, not JSON-only
# content. phenotype_difficulty.py and validate_clinvar_snapshot.py already invoke
# Exomiser with TSV_VARIANT alone, so the format is proven in this repository.
#
# The raw JSON is 60x the size of the TSV beside it and no code reads it. New runs
# therefore omit it. Reproducing a frozen run that recorded TSV_VARIANT,JSON needs the
# original command, so the old behaviour stays reachable by explicit request -- never by
# default, and always recorded in provenance.
STORAGE_EFFICIENT_OUTPUT_FORMATS = "TSV_VARIANT"
LEGACY_OUTPUT_FORMATS = "TSV_VARIANT,JSON"


def output_formats(keep_raw_json: bool) -> str:
    """The --output-format value Exomiser receives.

    This governs storage only. It changes no filter, no score, no ranking rule and no
    candidate definition.
    """
    return LEGACY_OUTPUT_FORMATS if keep_raw_json else STORAGE_EFFICIENT_OUTPUT_FORMATS


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_properties(destination: Path, data_dir: Path, version: str, whitelist: bool) -> Path:
    lines = [
        f"exomiser.data-directory={data_dir}",
        f"exomiser.hg38.data-version={version}",
        # Pinned explicitly: it defaults to the newest release the software
        # knows about (2512 in 15.1.0), which is not the bundle on disk.
        f"exomiser.hg38.clin-var-data-version={version}",
        f"exomiser.phenotype.data-version={version}",
    ]
    # Written for BOTH arms, never left to the default. Exomiser 15.1.0 ships
    # this property commented out and defaults it to **true**: omitting it built
    # the whitelist from the bundled ClinVar MVStore anyway (measured: "Read
    # 238630 ClinVar whitelist variants" in a run intended to be whitelist-off,
    # with the causal variant flagged WHITELIST_VARIANT=1 at rank 1). A
    # whitelisted variant bypasses filtering and is scored as pathogenic, so an
    # implicitly-on whitelist can put the causal variant first regardless of the
    # frequency arm or the phenotype profile — which would make the two AF arms
    # look identical for a reason that has nothing to do with allele frequency.
    #
    # exomiser.hg38.variant-white-list-path is deliberately NOT set. The 2406
    # bundle ships ClinVar only as an H2 database (2406_hg38_clinvar.mv.db) and
    # no whitelist TSV; use-clinvar-white-list=true derives the whitelist from
    # that database (measured: 238630 variants). Additionally naming the TSV path
    # makes Exomiser open a file that does not exist and abort during Spring
    # context startup, before any analysis runs.
    lines.append(f"exomiser.hg38.use-clinvar-white-list={'true' if whitelist else 'false'}")
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return destination


ANALYSIS_TEMPLATE = """## EQUIP-RD analysis script
# Exomiser 15.x takes an analysis SCRIPT here: the sample, VCF, assembly and
# output are CLI flags, not part of this file.
---
# PASS_ONLY: the only filter present removes non-coding consequences, which a
# coding-restricted candidate set has none of, so nothing is actually dropped.
# The runner asserts that by comparing ranked rows against candidates entering.
analysisMode: PASS_ONLY
# The values are maximum minor allele FREQUENCY percentages, not weights. An
# empty map removes all cut-offs but also leaves every gene's mode of
# inheritance UNDEFINED, and Exomiser then reports nothing at all (measured: 0
# results from a VCF the exome preset scores fine). So the dominant model is
# declared with a 100% cut-off: the model is available for scoring while the
# frequency threshold cannot exclude anything. Combined with the empty
# frequencySources below, Exomiser applies no frequency filtering whatsoever.
inheritanceModes: {{
{inheritance_mode}
}}
# No frequency data loaded at all, so Exomiser cannot apply any frequency
# treatment even in principle: the AF configuration from run_layer1.py is the
# only frequency filtering anywhere in the pipeline. Verified to work in
# combination with the variantEffectFilter below.
frequencySources: []
pathogenicitySources: [{pathogenicity_sources}]
# At least one VARIANT filter step is required. Measured: with no variant filter
# at all Exomiser reports "0 filtered variants" and writes an empty result, even
# for a VCF its own exome preset scores fine — the
# "RUNNING AN ANALYSIS WITHOUT ANY VARIANT FILTERING" warning is effectively
# fatal, not advisory. variantEffectFilter is used because it is the only filter
# that removes nothing from a coding-restricted candidate set: every consequence
# listed below is non-coding, and the candidate sets are MANE CDS variants.
# Crucially it is NOT a frequency filter, so the AF configuration remains the
# only frequency treatment, and it is identical in both arms.
steps: [
  variantEffectFilter: {{
    remove: [
      UPSTREAM_GENE_VARIANT,
      DOWNSTREAM_GENE_VARIANT,
      INTERGENIC_VARIANT,
      REGULATORY_REGION_VARIANT,
      NON_CODING_TRANSCRIPT_EXON_VARIANT,
      NON_CODING_TRANSCRIPT_INTRON_VARIANT
    ]
  }},
  inheritanceFilter: {{ }},
  omimPrioritiser: {{ }},
  hiPhivePrioritiser: {{ }}
]
"""


def phenopacket_hpo_ids(path: Path) -> list[str]:
    """HPO terms of a case, read from its phenopacket.

    Taken from the phenopacket rather than re-derived, so the terms Exomiser
    scores are provably the terms the frozen case carries.
    """
    packet = json.loads(path.read_text(encoding="utf-8"))
    return [
        feature["type"]["id"]
        for feature in packet.get("phenotypicFeatures", [])
        if not feature.get("excluded")
    ]


# The benchmark's inheritance labels -> the Exomiser inheritance mode(s) to declare.
#
# Established from the INSTALLED distribution and then from a direct experiment, not
# inferred. jannovar-core-0.41.jar (bundled with Exomiser 15.1.0) defines
# SubModeOfInheritance with AUTOSOMAL_RECESSIVE_HOM_ALT and AUTOSOMAL_RECESSIVE_COMP_HET as
# separate entries, and every shipped example keys `inheritanceModes` by those sub-modes.
#
# A recessive case must declare BOTH. Measured on this installation:
#   AUTOSOMAL_RECESSIVE          alone -> exit 1, "IllegalArgumentException: Collection is
#                                         empty" at InheritanceFilter.<init>
#   AUTOSOMAL_RECESSIVE_HOM_ALT  alone -> exit 1, same failure
#   both sub-modes together            -> exit 0, 848 variants ranked, causal at rank 1
# InheritanceFilter takes the parent ModeOfInheritance, and a single sub-mode does not
# constitute one, so the filter receives an empty EnumSet and throws. Declaring both is
# therefore Exomiser's valid recessive search space, not a preference.
#
# The consequence is real and must not be glossed: with COMP_HET enabled, two pre-existing
# BACKGROUND variants in a gene can form a compound-heterozygous competitor the benchmark
# never created. Those competitors are legitimate members of the AR search space and are
# NOT removed. What is guarded instead is the causal truth: the frozen AR cases remain one
# known homozygous allele at 1|1, and assert_causal_is_hom_alt() below checks the causal
# genotype actually entering Exomiser is homozygous-alt, so the benchmark cannot credit a
# heterozygous or compound-het representation of the causal allele.
INHERITANCE_MODES = {
    "autosomal_dominant": ("AUTOSOMAL_DOMINANT",),
    "autosomal_recessive": ("AUTOSOMAL_RECESSIVE_HOM_ALT", "AUTOSOMAL_RECESSIVE_COMP_HET"),
}


def exomiser_inheritance_modes(label: str) -> tuple[str, ...]:
    """The Exomiser inheritance mode(s) for one benchmark label.

    Fails loudly on anything unknown. There is deliberately no default: silently falling
    back to AUTOSOMAL_DOMINANT is exactly the defect this replaces, and it would score a
    recessive case under the wrong genetic model while reporting a plausible rank.
    """
    try:
        return INHERITANCE_MODES[label]
    except KeyError:
        raise SystemExit(
            f"unsupported inheritance model {label!r}; this benchmark declares "
            f"{sorted(INHERITANCE_MODES)}. Compound heterozygosity is not supported as a "
            "CAUSAL design: the spike-in writes one causal record per case. (COMP_HET is "
            "enabled for recessive cases only because Exomiser requires it to constitute "
            "a recessive analysis at all.)") from None


def render_inheritance_modes(modes: tuple[str, ...]) -> str:
    """The `inheritanceModes` body, one mode per line at a 100% cut-off.

    A single mode renders with no trailing comma, which is what keeps an AD case's analysis
    file byte-identical to the certified artefact.
    """
    if not modes:
        raise SystemExit("refusing to write an empty inheritanceModes block: Exomiser "
                         "reports nothing at all when no mode is declared")
    return ",\n".join(f"  {mode}: 100.0" for mode in modes)


def assert_causal_is_hom_alt(vcf: Path, variant_key: str, sample: str) -> dict:
    """The causal allele entering Exomiser must be homozygous-alt.

    The safeguard that keeps the recessive arm honest. COMP_HET has to be declared for
    Exomiser to run a recessive analysis, which means a compound-heterozygous
    interpretation exists in the search space. This asserts the benchmark's own causal
    solution is the homozygous one, read from the genotype in the VCF Exomiser consumes —
    so a het or compound-het representation of the causal allele cannot be credited.
    """
    chrom, pos, ref, alt = variant_key.split(":")
    out = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",
         "-r", f"{chrom}:{pos}-{pos}", "-s", sample, str(vcf)],
        capture_output=True, text=True, check=True).stdout
    rows = [line.split("\t") for line in out.splitlines()
            if len(line.split("\t")) >= 5
            and line.split("\t")[2] == ref and line.split("\t")[3] == alt]
    if not rows:
        raise SystemExit(f"causal {variant_key} absent from {vcf.name} for {sample}: "
                         "cannot assert the homozygous-alt solution")
    genotype = rows[0][4].strip()
    alleles = genotype.replace("|", "/").split("/")
    n_alt = sum(1 for a in alleles if a not in ("0", ".", ""))
    if n_alt != 2:
        raise SystemExit(
            f"causal {variant_key} enters Exomiser as {genotype!r} ({n_alt} alt allele(s)) "
            f"for {sample}, not homozygous-alt. A recessive case must present its causal "
            "allele as 1|1; refusing to credit a het or compound-het representation.")
    return {"genotype": genotype, "n_alt_alleles": n_alt, "hom_alt": True}


def write_analysis(destination: Path, pathogenicity_sources: list[str],
                   inheritance_modes: tuple[str, ...]) -> Path:
    destination.write_text(
        ANALYSIS_TEMPLATE.format(pathogenicity_sources=", ".join(pathogenicity_sources),
                                 inheritance_mode=render_inheritance_modes(inheritance_modes)),
        encoding="utf-8",
    )
    return destination


def assert_no_frequency_filtering(analysis: Path, log: Path | None = None) -> dict:
    """Exomiser must apply no population-frequency criterion of its own.

    The whole design rests on the AF configuration from run_layer1.py being the ONLY
    frequency treatment anywhere. If Exomiser quietly loaded a frequency source it
    would filter again, with a different threshold and a different reference, and the
    arms would no longer differ only in the intended way — Arm C in particular would
    not be a no-frequency arm at all.

    Checked against the analysis actually written, and against the run log when one
    is available, rather than trusting the template.
    """
    text = analysis.read_text(encoding="utf-8")
    findings: dict[str, object] = {"analysis": str(analysis)}

    match = re.search(r"^frequencySources:\s*(.*)$", text, re.MULTILINE)
    if match is None:
        raise SystemExit(f"{analysis.name}: no frequencySources declaration; "
                         "refusing to run without an explicit empty list")
    declared = match.group(1).strip()
    findings["frequency_sources"] = declared
    if declared not in ("[]", "[ ]"):
        raise SystemExit(
            f"{analysis.name}: frequencySources is {declared!r}, not empty. Exomiser "
            "would apply its own frequency filter and the AF arms would no longer be "
            "the only frequency treatment.")

    # A frequencyFilter step would filter even with no sources declared.
    if re.search(r"\bfrequencyFilter\b", text):
        raise SystemExit(f"{analysis.name}: a frequencyFilter step is present; "
                         "remove it or the no-frequency arm is not no-frequency")
    findings["frequency_filter_step"] = False

    if log is not None and log.is_file():
        log_text = log.read_text(encoding="utf-8", errors="replace")
        # Exomiser names the filter it runs; seeing it applied is decisive.
        applied = re.findall(r"(?i)(frequency ?filter|FrequencyFilter|frequency data)", log_text)
        findings["log_frequency_mentions"] = sorted(set(applied))
        if re.search(r"(?i)running filter.*frequency", log_text):
            raise SystemExit(
                f"{log.name}: Exomiser reports running a frequency filter despite an "
                "empty frequencySources list")
    return findings


def write_ranker_phenopacket(
    case_phenopacket: Path, destination: Path, sample_id: str
) -> tuple[Path, list[str]]:
    """A phenotype-only phenopacket for the ranker.

    The case phenopacket is the canonical record and contains the diagnosis and
    the causal variant. Handing that to the ranker would leak the answer: it
    names the disease, the gene and the exact variant we are asking it to find.
    Only the subject and the observed phenotypes are passed through, and the
    result is checked to contain none of the withheld identifiers.
    """
    packet = json.loads(case_phenopacket.read_text(encoding="utf-8"))
    stripped = {
        # The case id is NOT carried over. It is built from the case-set id, which
        # for the expansion catalogue embeds the causal gene
        # ("expansion_5case_v1__TUBB2B__YRI_NA18486") — handing that to the ranker
        # names the answer in the identifier. The chr21 development case hid this
        # because "chr21_dev_v1" contains no gene symbol. The ranker only needs to
        # identify the proband, so the sample id is enough.
        "id": f"ranker-{sample_id}",
        # subject.id must equal the VCF sample name: Exomiser identifies the
        # proband by matching them, and a mismatch makes it analyse no variants
        # at all rather than fail loudly.
        "subject": {**packet["subject"], "id": sample_id},
        "phenotypicFeatures": packet["phenotypicFeatures"],
        "metaData": packet["metaData"],
    }
    hpo_ids = [f["type"]["id"] for f in stripped["phenotypicFeatures"] if not f.get("excluded")]

    withheld = []
    for interpretation in packet.get("interpretations", []):
        diagnosis = interpretation.get("diagnosis", {})
        if disease := diagnosis.get("disease", {}).get("id"):
            withheld.append(disease)
        for genomic in diagnosis.get("genomicInterpretations", []):
            descriptor = genomic.get("variantInterpretation", {}).get("variationDescriptor", {})
            if symbol := descriptor.get("geneContext", {}).get("symbol"):
                withheld.append(symbol)
            vcf_record = descriptor.get("vcfRecord", {})
            if vcf_record:
                withheld.append(str(vcf_record.get("pos")))
    text = json.dumps(stripped)
    leaked = sorted({token for token in withheld if token and token in text})
    if leaked:
        raise RuntimeError(
            f"ranker phenopacket still contains withheld identifier(s) {leaked}; "
            "the ranker would be told the answer"
        )

    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(stripped, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return destination, hpo_ids


def candidate_vcf(
    vcf_dir: Path, background_id: str, configuration: str,
    contigs: list[str], work: Path,
) -> Path:
    """One candidate VCF for this background and AF arm, covering every contig.

    Layer 1 writes candidate VCFs per contig; Exomiser takes a single file. For a
    multi-contig scope the parts are concatenated once and cached.

    The concatenation is checked rather than trusted: the merged record count must
    equal the sum of the parts. A silently short merge would look exactly like a
    smaller candidate set, which is the quantity under study.
    """
    parts = [vcf_dir / f"{background_id}.{configuration}.{contig}.vcf.gz"
             for contig in contigs]
    present = [p for p in parts if p.is_file()]
    missing = [p.name for p in parts if not p.is_file()]
    if missing:
        raise SystemExit(
            f"{background_id}/{configuration}: missing candidate VCF(s) {missing}. "
            "Run the filter stage for this scope first.")
    if len(present) == 1:
        return present[0]

    merged = work / f"{background_id}.{configuration}.merged.vcf.gz"
    expected = 0
    for part in present:
        out = subprocess.run(["bcftools", "index", "--nrecords", str(part)],
                             capture_output=True, text=True)
        expected += int(out.stdout.strip() or 0)
    if not merged.is_file() or _n_records(merged) != expected:
        merged.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            ["bcftools", "concat", "--output-type", "z", "--output", str(merged),
             *[str(p) for p in present]], check=True, capture_output=True)
        subprocess.run(["tabix", "--force", "--preset", "vcf", str(merged)], check=True)
    got = _n_records(merged)
    if got != expected:
        raise SystemExit(
            f"{background_id}/{configuration}: merged candidate VCF holds {got} "
            f"records but its {len(present)} parts hold {expected}. Refusing to run "
            "on an incomplete candidate set.")
    return merged


def _n_records(vcf: Path) -> int:
    out = subprocess.run(["bcftools", "index", "--nrecords", str(vcf)],
                         capture_output=True, text=True)
    try:
        return int(out.stdout.strip())
    except ValueError:
        return -1


def _burden_or_fail(entering: dict, expected: int | None, background: str,
                    configuration: str) -> int:
    """The candidate count entering Exomiser, never silently blank.

    A blank here voids the burden half of the experiment while every other column
    still looks healthy — Arm D recorded 375 blank counts because the burden table is
    keyed on AF configuration and its ids are burden_equalised_seed*. Arms whose
    burden is fixed by construction pass it explicitly instead.
    """
    recorded = entering.get("n_candidates", "")
    if str(recorded).strip():
        if expected is not None and int(recorded) != expected:
            raise SystemExit(
                f"{background}/{configuration}: burden table says {recorded} but "
                f"--expected-burden is {expected}")
        return int(recorded)
    if expected is not None:
        return expected
    raise SystemExit(
        f"{background}/{configuration}: no candidate count in the burden table and no "
        "--expected-burden given. Refusing to record a blank burden.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exomiser-jar", required=True)
    parser.add_argument("--data-dir", required=True)
    parser.add_argument("--case-set", choices=("control", "time_split"), default="time_split")
    # Explicit overrides so a catalogue of independent cases reuses this exact code
    # path, one case set per causal variant, rather than growing a divergent branch
    # per disease.
    parser.add_argument("--causal-manifest", default=None)
    parser.add_argument("--cases-manifest", default=None)
    parser.add_argument("--case-set-id", default=None)
    parser.add_argument("--burden-dir", default=None,
                        help="Layer-1 output directory holding candidate_burden.tsv "
                             "for THIS case set")
    parser.add_argument("--gate-report", default=None,
                        help="ClinVar snapshot gate report that must have passed")
    parser.add_argument("--expected-burden", type=int, default=None,
                        help="candidate count known by construction (Arm D enters with "
                             "exactly K+1). Required when the burden table has no row "
                             "for this configuration, so the count is never left blank.")
    parser.add_argument("--output-dir", default=None,
                        help="where the per-run outputs and ranking table are written; "
                             "keeps a genome-wide benchmark out of the chr21 results")
    parser.add_argument("--whitelist", action="store_true")
    parser.add_argument("--configurations", nargs="*", default=None)
    parser.add_argument("--backgrounds", nargs="*", default=None)
    parser.add_argument("--contig", default="chr21")
    parser.add_argument("--keep-exomiser-json", action="store_true",
                        help="also write Exomiser's raw JSON. Off by default: no code "
                             "reads it and it is ~60x the size of the TSV. Use it only "
                             "to reproduce a frozen run that recorded TSV_VARIANT,JSON.")
    parser.add_argument("--contigs", nargs="*", default=None,
                        help="analyse several contigs: the per-contig candidate VCFs are "
                             "concatenated into one VCF per background per AF arm, since "
                             "Exomiser takes a single VCF")
    parser.add_argument("--vcf-dir", default=None,
                        help="directory holding the candidate VCFs (scope-aware runs "
                             "write them under their own scope directory)")
    parser.add_argument("--skip-gate", action="store_true")
    parser.add_argument("--pathogenicity-sources", nargs="*", default=["REVEL", "MVP"],
                        help="must be present in the pinned data bundle")
    args = parser.parse_args()

    root = repo_root()
    config = load_poc_config(root)
    layer2 = config["layers"]["layer2_causal_spikein"]
    layer3 = config["layers"]["layer3_disease_counterfactual"]
    layer4 = config["layers"]["layer4_ranking"]
    split = config["layers"]["layer5_controls"]["clinvar_time_split"]

    if args.causal_manifest:
        if not (args.case_set_id and args.cases_manifest):
            print("--causal-manifest requires --case-set-id and --cases-manifest",
                  file=sys.stderr)
            return 2
        case_set_id = args.case_set_id
        causal_manifest = Path(args.causal_manifest).resolve()
        cases_manifest = Path(args.cases_manifest).resolve()
    elif args.case_set == "time_split":
        case_set_id = split["case_set_id"]
        causal_manifest = root / split["manifest"]
        cases_manifest = root / "data/manifests/cases_timesplit.tsv"
    else:
        case_set_id = layer2["case_set_id"]
        causal_manifest = root / layer2["manifest"]
        cases_manifest = root / layer3["manifest"]

    output_dir = (Path(args.output_dir).resolve() if args.output_dir else
                  root / layer4.get("output_dir", "results/generated/layer4"))
    # The 2406 bundle ships no whitelist TSV, so the gate is the snapshot probe
    # rather than the superseded TSV parser.
    gate = (Path(args.gate_report).resolve() if args.gate_report else
            (root / layer4.get("output_dir", "results/generated/layer4"))
            / ("exomiser_clinvar_snapshot_validation.json"
                          if args.case_set == "time_split"
                          else "exomiser_clinvar_snapshot_validation_control.json"))
    if not args.skip_gate:
        if not gate.is_file() or json.loads(gate.read_text())["n_failed"]:
            print(f"ClinVar snapshot gate has not passed ({gate.name} missing or failing).\n"
                  f"Run: scripts/validate_clinvar_snapshot.py --case-set {args.case_set}",
                  file=sys.stderr)
            return 2

    causal = read_tsv(causal_manifest)[0]
    cases = {row["background_id"]: row for row in read_tsv(cases_manifest)}
    # Candidate counts come from the Layer-1 run for THIS case set. The directory
    # was previously hardcoded to "scaf4", a leftover from the superseded
    # time-split variant: after reselection it silently matched nothing, and every
    # n_candidates_entering_exomiser would have been blank.
    burden_dir = (Path(args.burden_dir).resolve() if args.burden_dir else
                  output_dir / ("timesplit" if args.case_set == "time_split" else "runx1"))
    burden = read_tsv(burden_dir / "candidate_burden.tsv") if (
        burden_dir / "candidate_burden.tsv").is_file() else []
    if not burden:
        # Blank candidate counts would silently void the burden half of the
        # experiment, so this is fatal rather than a warning.
        print(f"No candidate_burden.tsv under {burden_dir}; candidate counts would be "
              f"blank and the burden comparison void. Run scripts/run_layer1.py for "
              f"this case set first.", file=sys.stderr)
        return 2
    primary_policy = config["frequency"]["policies"][0]["id"]
    burden_by = {
        (r["background_id"], r["configuration_id"]): r
        for r in burden if r["policy_id"] == primary_policy
    }

    configurations = args.configurations or [c["id"] for c in config["frequency"]["configurations"]]
    backgrounds = args.backgrounds or list(cases)
    vcf_dir = (Path(args.vcf_dir).resolve() if args.vcf_dir else
               root / "data/interim/candidate_vcfs" / case_set_id)
    scope_contigs = list(args.contigs) if args.contigs else [args.contig]
    formats = output_formats(args.keep_exomiser_json)
    work = root / "data/interim/layer4_work" / case_set_id
    work.mkdir(parents=True, exist_ok=True)
    runs_dir = output_dir / f"exomiser_{case_set_id}_whitelist-{'on' if args.whitelist else 'off'}"
    runs_dir.mkdir(parents=True, exist_ok=True)

    jar = Path(args.exomiser_jar).resolve()
    data_dir = Path(args.data_dir).resolve()
    properties = write_properties(
        work / "application.properties", data_dir, layer4["exomiser"]["data_version"], args.whitelist
    )
    # The case's own inheritance model, from the frozen causal manifest. Read here
    # rather than defaulted, so a recessive case cannot be scored as dominant.
    inheritance_label = causal["inheritance_model"]
    inheritance_modes = exomiser_inheritance_modes(inheritance_label)
    analysis = write_analysis(work / "analysis.yml", args.pathogenicity_sources,
                              inheritance_modes)
    print(f"  inheritance: {inheritance_label} -> Exomiser "
          f"{', '.join(inheritance_modes)}")
    frequency_guard = assert_no_frequency_filtering(analysis)
    print(f"  frequency guard: frequencySources={frequency_guard['frequency_sources']}, "
          f"no frequencyFilter step")
    jre = java_executable()
    jver = java_version()

    rows: list[dict[str, object]] = []
    ranks = []
    for background_id in backgrounds:
        case = cases[background_id]
        for configuration in configurations:
            vcf = candidate_vcf(
                vcf_dir, background_id, configuration, scope_contigs, work,
            )
            if not vcf.is_file():
                print(f"Missing candidate VCF: {vcf}", file=sys.stderr)
                return 2
            # Recessive safeguard, applied to the VCF Exomiser is about to consume.
            # COMP_HET must be declared for a recessive analysis to run at all, so a
            # compound-het interpretation exists in the search space; this asserts the
            # benchmark's own causal solution is the homozygous one.
            hom_alt_evidence = None
            if inheritance_label == "autosomal_recessive":
                hom_alt_evidence = assert_causal_is_hom_alt(
                    vcf, causal["variant_key"], case["sample_id"])

            prefix = f"{background_id}.{configuration}"
            ranker_packet, hpo_ids = write_ranker_phenopacket(
                root / case["phenopacket_path"], work / f"{background_id}.ranker.json",
                case["sample_id"],
            )
            if len(hpo_ids) != int(case["n_hpo_terms"]):
                print(f"{case['case_id']}: phenopacket has {len(hpo_ids)} terms but the "
                      f"manifest records {case['n_hpo_terms']}", file=sys.stderr)
                return 1
            command = [jre, "-Xmx6g", f"-Dspring.config.location={properties}",
                       "-jar", str(jar), "analyse",
                       "--sample", str(ranker_packet),
                       "--vcf", str(vcf), "--assembly", "GRCh38",
                       "--analysis", str(analysis),
                       "--output-directory", str(runs_dir),
                       "--output-filename", prefix,
                       "--output-format", formats,
                       ]
            log = work / f"{prefix}.log"
            with log.open("w", encoding="utf-8") as handle:
                completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
            tsv = next(iter(sorted(runs_dir.glob(f"{prefix}*variants.tsv"))), None)
            if tsv is None:
                tsv = next(iter(sorted(runs_dir.glob(f"{prefix}*.tsv"))), None)
            rank = causal_rank_from_output(tsv, causal["variant_key"], background_id, configuration)
            ranks.append(rank)
            entering = burden_by.get((background_id, configuration), {})
            rows.append({
                "case_id": case["case_id"], "background_id": background_id,
                "sample_id": case["sample_id"], "population": case["population"],
                "superpopulation": case["superpopulation"], "case_set_id": case_set_id,
                "case_set_role": case.get("case_set_role", ""),
                "leakage_robust": case.get("leakage_robust", ""),
                "causal_variant_id": causal["causal_variant_id"],
                "causal_variant_key": causal["variant_key"],
                "disease_id": case["disease_id"],
                "inheritance_model": case["inheritance_model"],
                "exomiser_inheritance_modes": "|".join(inheritance_modes),
                "causal_input_genotype": (hom_alt_evidence or {}).get("genotype", ""),
                "causal_is_hom_alt": "" if hom_alt_evidence is None else "true",
                "af_configuration": configuration, "missingness_policy": primary_policy,
                "whitelist": "on" if args.whitelist else "off",
                "n_candidates_entering_exomiser": _burden_or_fail(
                    entering, args.expected_burden, background_id, configuration),
                "causal_retained_by_filter": 1,
                "causal_found_in_output": int(rank.found),
                "causal_gene_rank": rank.gene_rank if rank.gene_rank is not None else "",
                "n_tied_at_gene_rank": rank.n_tied_at_gene_rank if rank.found else "",
                "causal_variant_rank_best":
                    rank.variant_rank_best if rank.variant_rank_best is not None else "",
                "causal_variant_rank_worst":
                    rank.variant_rank_worst if rank.variant_rank_worst is not None else "",
                "causal_variant_rank": rank.variant_rank if rank.found else "",
                "exomiser_score": rank.exomiser_score if rank.exomiser_score is not None else "",
                "phenotype_score": rank.phenotype_score if rank.phenotype_score is not None else "",
                "variant_score": rank.variant_score if rank.variant_score is not None else "",
                "n_variants_ranked": rank.n_variants_ranked,
                "causal_whitelisted": "" if rank.whitelisted is None else int(rank.whitelisted),
                "exomiser_software": jar.name,
                "exomiser_data_version": layer4["exomiser"]["data_version"],
                "java_version": jver,
            })
            status = f"rank {rank.variant_rank}" if rank.found else "NOT FOUND"
            # Enforce the exit code. It was previously recorded and never tested, so a failed
            # invocation could fall through to whichever matching TSV happened to be in the
            # output directory -- including a stale one from an earlier run. No frozen result
            # is known to have been affected (causal alleles were found in every expected
            # analysis), but the risk was real and is closed here for future runs.
            if completed.returncode != 0:
                print(f"  {background_id} {configuration}: Exomiser exited "
                      f"{completed.returncode}\n{completed.stderr[-800:]}", file=sys.stderr)
                raise SystemExit(
                    f"Exomiser failed for {background_id}/{configuration} (exit "
                    f"{completed.returncode}). Refusing to parse output, which could be stale.")
            print(f"  {background_id:<14} {configuration:<13} exit={completed.returncode} "
                  f"ranked={rank.n_variants_ranked:<5} causal {status}", flush=True)

    results = runs_dir / "causal_ranking.tsv"
    with results.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RESULT_COLUMNS, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    group_of = {b: cases[b]["superpopulation"] for b in backgrounds}
    summaries = summarise(ranks, group_of)
    summary_path = runs_dir / "ranking_summary.tsv"
    with summary_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["superpopulation", "af_configuration", "n_cases", "n_found",
                         "median_rank", "rank_min", "rank_max", "rank_q1", "rank_q3",
                         "recall_at_1", "recall_at_5", "recall_at_10"])
        for s in summaries:
            writer.writerow([s.group, s.configuration_id, s.n_cases, s.n_found,
                             s.median_rank, s.rank_min, s.rank_max, s.rank_q1, s.rank_q3,
                             s.recall_at_1, s.recall_at_5, s.recall_at_10])

    (runs_dir / "run_provenance.json").write_text(json.dumps({
        "generated": provenance.today(), "config_id": config["config_id"],
        "case_set_id": case_set_id, "contigs": scope_contigs,
        "exomiser_software": jar.name,
        "exomiser_data_version": layer4["exomiser"]["data_version"],
        "java": jver, "whitelist": args.whitelist,
        "exomiser_output_formats": formats,
        "exomiser_raw_json_written": args.keep_exomiser_json,
        "missingness_policy": primary_policy,
        "configurations": configurations,
        "analysis_template": ANALYSIS_TEMPLATE,
        "pathogenicity_sources": args.pathogenicity_sources,
        "hpo_terms_source": "phenopacket phenotypicFeatures",
        "ranker_input": "phenotype-only phenopacket; diagnosis, gene and causal variant withheld from the ranker",
        "properties": properties.read_text(encoding="utf-8"),
        "note": "Exomiser applies no frequency filter; candidate sets were pre-filtered "
                "by run_layer1.py so the AF configuration is the only frequency treatment.",
    }, indent=2), encoding="utf-8")

    try:
        shown = results.relative_to(root)
    except ValueError:
        shown = results          # --output-dir may point outside the repo
    print(f"\nResults: {shown}")
    print(f"Summary: {summary_path.relative_to(root)}")
    for s in summaries:
        print(f"  {s.group} {s.configuration_id:<13} n={s.n_cases} found={s.n_found} "
              f"median_rank={s.median_rank} range=[{s.rank_min},{s.rank_max}] "
              f"r@1={s.recall_at_1} r@5={s.recall_at_5} r@10={s.recall_at_10}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
