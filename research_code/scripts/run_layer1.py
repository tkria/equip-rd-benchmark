#!/usr/bin/env python3
"""Layer 1 — candidate burden under global AF versus group-max AF filtering.

Reads the cached carried-variant VCFs written by ``scripts/extract_backgrounds.py``,
annotates each variant from the local gnomAD panel, applies both frequency
configurations from ``configs/poc.yaml`` through ``equip_rd.frequency.evaluate``,
and reports candidate burden per background per configuration.

The design is paired: each background is evaluated under every configuration, so
the comparison is taken inside a background before anything is pooled by ancestry
group. Three things are reported alongside the primary count because it cannot be
interpreted without them: the carried-variant denominator, the breakdown by
missing-frequency status, and the count of variants where the global filter is
stricter than the group-max filter.

Nothing is downloaded: the background cache and the frequency panel are local.

    python scripts/run_layer1.py --contigs chr21
    python scripts/run_layer1.py                      # every contig with a cache and a panel
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from equip_rd import provenance  # noqa: E402
from equip_rd.config import load_poc_config, load_resources, repo_root  # noqa: E402
from equip_rd.frequency import (  # noqa: E402
    ALL_STATUSES,
    FrequencyAnnotation,
    GroupMaxPolicy,
    augmented_group_max_policy,
    MissingnessPolicy,
    STATISTIC_GLOBAL_AF,
    STATISTIC_GROUP_MAX_AF,
    evaluate,
)
from equip_rd.layer1 import BurdenTable, carriers, paired_comparison, zygosity  # noqa: E402
from equip_rd.reference_perturbation import MODE_AUGMENTED_GROUP  # noqa: E402
from equip_rd.reference_perturbation import apply_condition as apply_reference_condition
from equip_rd.variants import is_snv, variant_key  # noqa: E402


def require_tools(*names: str) -> None:
    missing = [name for name in names if shutil.which(name) is None]
    if missing:
        raise SystemExit(
            f"Missing command-line tool(s): {', '.join(missing)}. "
            "Activate the tools environment: mamba activate equip-rd-tools"
        )


def run(command: list[str]) -> str:
    return subprocess.run(command, check=True, capture_output=True, text=True).stdout


def display(path: Path, root: Path) -> str:
    """Path relative to the repository when it is inside it, absolute otherwise."""
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def read_manifest(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def vcf_samples(path: Path) -> list[str]:
    return run(["bcftools", "query", "--list-samples", str(path)]).split()


def cache_variants(path: Path, samples: list[str], min_alt: int):
    """Yield ``(chrom, pos, ref, alt, carriers, zygosities)`` from the cache."""
    formatted = run(
        ["bcftools", "query", "--format", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(path)]
    )
    for line in formatted.splitlines():
        cells = line.split("\t")
        if len(cells) != 4 + len(samples):
            continue
        genotypes = cells[4:]
        yield (
            cells[0],
            int(cells[1]),
            cells[2],
            cells[3],
            carriers(samples, genotypes, min_alt_alleles=min_alt),
            {sample: zygosity(cell) for sample, cell in zip(samples, genotypes)},
        )



_COMPONENT_CACHE: dict[tuple[str, int | None], dict] = {}


def load_component_counts(
    panel_dir: Path, contig: str, level: int | None, wanted: set[str], *, group: str | None,
    expected_case_set: str | None = None,
) -> dict[str, tuple[int | None, int | None]]:
    """Published downsampled AC/AN for one group at one level, for the wanted variants.

    Restricted to ``wanted`` so only the variants under analysis are held: the AFR panel is
    23 million rows across 22 contigs and loading it whole would be pointless as well as
    large.

    A variant absent from the panel is simply not in the returned mapping, and the caller
    turns that into an explicitly missing component rather than ``AF = 0``. ``AC = 0`` with
    ``AN > 0`` is a genuine observed zero and is returned as such -- the two cases are
    different claims and are kept different.
    """
    if level is None or group is None:
        raise SystemExit(
            "--component-panel-dir requires --component-level and a condition naming a group")

    # Fast path: a compact lookup restricted to the analysed universe. Streaming the full
    # 39.4 M-row panel once per (level x disease) measured at ~4.5 min per case-condition,
    # about 15 h for the stage; the compact file is ~140k rows and reads in under a second.
    # The counts are identical -- this is a performance path, not a different source.
    compact = panel_dir.parent / f"{group}_compact" / f"{group}_component_compact.tsv.gz"
    if compact.is_file():
        # Cached across contigs within this process. run_layer1 is invoked once per
        # (level x disease) and then loops 22 contigs; re-reading and re-parsing the whole
        # compact file each time cost ~3 min of the ~4 min per case-condition.
        cache_key = (str(compact), level)
        cached = _COMPONENT_CACHE.get(cache_key)
        if cached is not None:
            return {k: v for k, v in cached.items() if k in wanted}
        manifest = compact.parent / "compact_provenance.json"
        if manifest.is_file():
            declared = json.loads(manifest.read_text(encoding="utf-8"))
            if expected_case_set and declared.get("case_set_id") != expected_case_set:
                raise SystemExit(
                    f"compact component panel was built for case set "
                    f"{declared.get('case_set_id')!r} but this run is {expected_case_set!r}. "
                    "Rebuild it: a different case set has a different analysed universe, and "
                    "reusing this file would report unseen variants as absent evidence.")
        ac_field, an_field = f"n{level}_AC", f"n{level}_AN"
        counts: dict[str, tuple[int | None, int | None]] = {}
        with gzip.open(compact, "rt", encoding="utf-8", errors="replace") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if ac_field not in (reader.fieldnames or []):
                raise SystemExit(f"level {level} absent from {compact.name}")
            for row in reader:
                key = row["variant_key"]
                raw_ac, raw_an = row[ac_field], row[an_field]
                counts[key] = (
                    int(raw_ac) if raw_ac not in ("", ".", "NA") else None,
                    int(raw_an) if raw_an not in ("", ".", "NA") else None,
                )
        _COMPONENT_CACHE[cache_key] = counts
        return {k: v for k, v in counts.items() if k in wanted}

    path = panel_dir / f"{group}_downsampling.{contig}.tsv.gz"
    if not path.is_file():
        raise SystemExit(
            f"missing component panel for {contig} at {path}. Refusing to continue: falling "
            "back to the full reference would report the baseline as a downsampled result.")
    ac_field, an_field = f"n{level}_AC", f"n{level}_AN"
    counts: dict[str, tuple[int | None, int | None]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if ac_field not in (reader.fieldnames or []):
            raise SystemExit(
                f"level {level} absent from {path.name}; available levels are "
                f"{sorted({f.split('_')[0][1:] for f in (reader.fieldnames or []) if f.startswith('n')})}")
        for row in reader:
            key = row["variant_key"]
            if key not in wanted:
                continue
            raw_ac, raw_an = row[ac_field], row[an_field]
            counts[key] = (
                int(raw_ac) if raw_ac not in ("", ".", "NA") else None,
                int(raw_an) if raw_an not in ("", ".", "NA") else None,
            )
    return counts


def annotate_from_panel(
    panel: Path, positions: list[tuple[str, int]], config: dict, work_dir: Path
) -> dict[str, FrequencyAnnotation]:
    """Look the required positions up in the local frequency panel.

    Only the positions carried by the backgrounds are requested, so this stays
    small regardless of how many records the panel holds.
    """
    if not positions:
        return {}
    fields = config["frequency"]["fields"]
    groups = list(config["frequency"]["all_groups"])
    columns = ["%CHROM", "%POS", "%REF", "%ALT", "%FILTER",
               f"%INFO/{fields['global_af']}", f"%INFO/{fields['global_ac']}",
               f"%INFO/{fields['global_an']}"]
    # Per group: AF, AN, then AC. AC is additive — no frequency rule reads it — and is
    # queried because a group's allele count cannot be recovered from AF x AN: gnomAD
    # reports AF to ~6 significant figures, so the product is off by one at large counts.
    # Appended last within each group's triple so the AF/AN offsets below are unchanged in
    # meaning; both are derived from `len(per_group)` rather than hard-coded strides.
    per_group = ("group_af_template", "group_an_template", "group_ac_template")
    for group in groups:
        for template in per_group:
            columns.append("%INFO/" + fields[template].format(group=group))

    work_dir.mkdir(parents=True, exist_ok=True)
    regions = work_dir / "panel_positions.tsv"
    with regions.open("w", encoding="utf-8") as handle:
        for chrom, pos in sorted(set(positions), key=lambda p: (p[0], p[1])):
            handle.write(f"{chrom}\t{pos}\n")

    output = run(
        ["bcftools", "query", "--format", "\t".join(columns) + "\n",
         "--regions-file", str(regions), str(panel)]
    )

    def number(cell: str) -> float | None:
        return None if cell in (".", "", "NaN") else float(cell)

    annotations: dict[str, FrequencyAnnotation] = {}
    for line in output.splitlines():
        cells = line.split("\t")
        if len(cells) != len(columns):
            continue
        group_af: dict[str, float | None] = {}
        group_an: dict[str, int | None] = {}
        group_ac: dict[str, int | None] = {}
        stride = len(per_group)
        first = 8                       # columns 0-7 are the fixed site/global block
        for index, group in enumerate(groups):
            base = first + index * stride
            group_af[group] = number(cells[base])
            an = number(cells[base + 1])
            group_an[group] = None if an is None else int(an)
            group_ac_value = number(cells[base + 2])
            group_ac[group] = None if group_ac_value is None else int(group_ac_value)
        ac = number(cells[6])
        an = number(cells[7])
        annotations[variant_key(cells[0], int(cells[1]), cells[2], cells[3])] = FrequencyAnnotation(
            matched=True,
            filter_pass=cells[4] == "PASS",
            global_af=number(cells[5]),
            global_ac=None if ac is None else int(ac),
            global_an=None if an is None else int(an),
            group_af=group_af,
            group_an=group_an,
            group_ac=group_ac,
        )
    return annotations


def git_provenance(root: Path) -> dict[str, str]:
    def git(*arguments: str) -> str:
        try:
            return subprocess.run(
                ["git", "-C", str(root), *arguments],
                check=True, capture_output=True, text=True,
            ).stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError):
            return ""

    return {
        "commit": git("rev-parse", "HEAD"),
        "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        # A dirty tree means the outputs cannot be traced to a commit alone.
        "uncommitted_changes": "yes" if git("status", "--porcelain") else "no",
    }


def tool_versions() -> dict[str, str]:
    versions = {}
    for tool in ("bcftools", "tabix"):
        try:
            versions[tool] = run([tool, "--version"]).splitlines()[0]
        except Exception:  # a missing version string must not abort a run
            versions[tool] = "unknown"
    versions["python"] = sys.version.split()[0]
    return versions


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", nargs="*", help="restrict to these contigs")
    parser.add_argument("--output-dir", default=None)
    # Layer 2 reuses this script unchanged by pointing it at the spiked cache.
    # There is deliberately no separate spike-in analysis script: the whole
    # value of the counterfactual is that the same code scores both.
    parser.add_argument("--cache-dir", default=None,
                        help="background cache directory (default: backgrounds.extraction.cache_dir)")
    parser.add_argument("--cache-pattern", default="backgrounds.{contig}.coding.vcf.gz",
                        help="cache filename pattern")
    parser.add_argument("--causal-manifest", default=None,
                        help="causal-variant manifest; enables causal-retention reporting")
    parser.add_argument("--write-no-frequency-vcfs", action="store_true",
                        help="also export Arm C: every analysis-eligible carried "
                             "variant, with no frequency filtering applied")
    parser.add_argument("--write-candidate-vcfs", default=None, metavar="DIR",
                        help="write one VCF per background per configuration containing "
                             "exactly that background's candidate set. This is what a "
                             "downstream ranker consumes, so the ranked variant set is by "
                             "construction the set this script scored.")
    parser.add_argument("--vcf-policy", default=None, metavar="POLICY_ID",
                        help="which missingness policy the exported VCFs use "
                             "(default: the primary policy)")
    # Reference-perturbation axis: OPT-IN, and off unless both flags are given. It
    # transforms the reference evidence between annotate_from_panel and evaluate,
    # changing which frequency the existing rule sees while leaving the rule — statistic,
    # threshold, missingness policy — entirely alone. With these flags absent the
    # annotation is passed through by identity, so Arms A/B/C/D are bit-identical.
    parser.add_argument("--reference-perturbation-config", default=None, metavar="YAML",
                        help="opt in to the reference-perturbation axis "
                             "(configs/reference_perturbation.yaml)")
    parser.add_argument("--reference-condition", default=None, metavar="CONDITION_ID",
                        help="which condition from that config to apply; requires "
                             "--reference-perturbation-config")
    # Matched-N: per-variant published downsampled counts for one group's component. The
    # module stays file-free -- the counts are loaded here and injected, so every mode there
    # remains a pure function of its arguments.
    parser.add_argument("--component-panel-dir", default=None, metavar="DIR",
                        help="directory of <group>_downsampling.<contig>.tsv.gz files "
                             "supplying the downsampled component counts")
    # Restrict which frozen backgrounds are evaluated. Default None = all, so every existing
    # invocation and every completed result is unchanged. Needed for a scope-limited component
    # panel: if the panel only covers one superpopulation's analysed universe, evaluating the
    # other backgrounds would compute their group-max from an incomplete component and leave
    # invalid rows on disk for someone to read later.
    parser.add_argument("--superpopulations", nargs="*", default=None, metavar="SUPERPOP",
                        help="only evaluate backgrounds in these superpopulations")
    parser.add_argument("--populations", nargs="*", default=None, metavar="POP",
                        help="only evaluate backgrounds with these reported populations. "
                             "Needed where a superpopulation label is not selective enough: "
                             "FIN and CEU are both EUR, so --superpopulations EUR would merge "
                             "them, while --populations CEU keeps them apart.")
    parser.add_argument("--background-manifest", default=None, metavar="TSV",
                        help="background manifest to read. Defaults to "
                             "backgrounds.frozen_manifest, so the frozen runs are unchanged.")
    parser.add_argument("--component-case-set", default=None, metavar="CASE_SET_ID",
                        help="case set this run belongs to; the compact component panel is\n"
                             "refused if it was built for a different analysed universe")
    parser.add_argument("--component-level", type=int, default=None, metavar="N",
                        help="which downsampling level (in INDIVIDUALS) to read from that "
                             "panel; must match the condition's downsampling_n")
    args = parser.parse_args()

    if bool(args.reference_condition) != bool(args.reference_perturbation_config):
        print("--reference-condition and --reference-perturbation-config must be given "
              "together: a condition without its config has no resource version, and a "
              "config without a condition is ambiguous.", file=sys.stderr)
        return 2

    require_tools("bcftools")
    root = repo_root()
    config = load_poc_config(root)
    registry = load_resources(root)
    layer1 = config["layers"]["layer1_reference_frequency"]

    manifest_path = root / (args.background_manifest
                            or config["backgrounds"]["frozen_manifest"])
    cache_dir = (Path(args.cache_dir).resolve() if args.cache_dir
                 else root / config["backgrounds"]["extraction"]["cache_dir"])
    panel_dir = (root / config["frequency"]["panel_path"]).parent
    merged_panel = root / config["frequency"]["panel_path"]
    output_dir = (Path(args.output_dir).resolve() if args.output_dir
                  else root / layer1["output_dir"])

    if not manifest_path.is_file():
        print(f"Missing {manifest_path}. Run scripts/select_backgrounds.py.", file=sys.stderr)
        return 2

    all_groups = list(config["frequency"]["all_groups"])
    all_backgrounds = read_manifest(manifest_path)
    # The full map is kept for the cache sanity check below -- a cache sample outside the
    # frozen manifest is still an error -- while evaluation is restricted separately.
    background_of_sample = {row["sample_id"]: row["background_id"] for row in all_backgrounds}
    if args.superpopulations or args.populations:
        backgrounds = list(all_backgrounds)
        described = []
        if args.superpopulations:
            wanted = set(args.superpopulations)
            backgrounds = [r for r in backgrounds if r["superpopulation"] in wanted]
            described.append(f"superpopulation in {', '.join(sorted(wanted))}")
        if args.populations:
            wanted = set(args.populations)
            backgrounds = [r for r in backgrounds if r["population"] in wanted]
            described.append(f"population in {', '.join(sorted(wanted))}")
        if not backgrounds:
            print(f"no backgrounds matched {'; '.join(described)}", file=sys.stderr)
            return 1
        selected_samples = {r["sample_id"] for r in backgrounds}
        print(f"restricted to {len(backgrounds)} background(s): {'; '.join(described)}")
    else:
        backgrounds = all_backgrounds
        selected_samples = set(background_of_sample)
    group_of_background = {row["background_id"]: row["superpopulation"] for row in backgrounds}

    # Resolve the reference condition, if one was requested. `None` is the certified
    # path. The frequency rule is NOT read from this config: it stays single-sourced in
    # poc.yaml, and the loader asserts the config's restated copy still agrees so this
    # axis cannot drift the preregistered threshold.
    reference_condition = None
    if args.reference_perturbation_config:
        import yaml as _yaml

        from equip_rd.reference_perturbation import conditions_from_axis_config

        block = _yaml.safe_load(Path(args.reference_perturbation_config).read_text())
        declared = block.get("frequency_rule") or {}
        if declared:
            if float(declared.get("threshold", config["frequency"]["threshold"])) != float(
                    config["frequency"]["threshold"]):
                print(f"{args.reference_perturbation_config} restates threshold "
                      f"{declared.get('threshold')} but configs/poc.yaml says "
                      f"{config['frequency']['threshold']}; the perturbation axis must "
                      f"not redefine the preregistered threshold.", file=sys.stderr)
                return 2
            if (declared.get("missingness_policy")
                    and declared["missingness_policy"] != config["frequency"]["missingness"]["policy_id"]):
                print("reference-perturbation config disagrees with poc.yaml on the "
                      "missingness policy; refusing to run.", file=sys.stderr)
                return 2
        available = {c.condition_id: c for c in conditions_from_axis_config(block)}
        if args.reference_condition not in available:
            print(f"unknown reference condition {args.reference_condition!r}; declared: "
                  f"{sorted(available)}", file=sys.stderr)
            return 2
        reference_condition = available[args.reference_condition]
        print(f"reference perturbation ON: {reference_condition.condition_id} "
              f"(mode={reference_condition.mode}, "
              f"exact={reference_condition.is_exact})")

    # Work contig by contig, using whichever contigs have both a background cache
    # and a frequency panel. Coverage is reported explicitly so a partial run can
    # never be mistaken for a genome-wide one.
    requested = args.contigs or config["genome"]["analysis_contigs"]
    usable: list[tuple[str, Path, Path]] = []
    missing_cache: list[str] = []
    missing_panel: list[str] = []
    for contig in requested:
        cache = cache_dir / args.cache_pattern.format(contig=contig)
        panel = (
            merged_panel
            if merged_panel.is_file()
            else panel_dir / "per_contig" / f"gnomad.exomes.v4.1.{contig}.af_panel.vcf.gz"
        )
        if not cache.is_file():
            missing_cache.append(contig)
        elif not panel.is_file():
            missing_panel.append(contig)
        else:
            usable.append((contig, cache, panel))

    if missing_cache:
        print(f"No background cache for: {', '.join(missing_cache)} "
              f"(run scripts/extract_backgrounds.py)", file=sys.stderr)
    if missing_panel:
        print(f"No frequency panel for: {', '.join(missing_panel)} "
              f"(run scripts/build_gnomad_af_panel.py)", file=sys.stderr)
    if not usable:
        print("Nothing to do.", file=sys.stderr)
        return 2

    configurations = config["frequency"]["configurations"]
    statistics = {item["statistic"] for item in configurations}
    if {STATISTIC_GLOBAL_AF, STATISTIC_GROUP_MAX_AF} - statistics:
        print(f"Layer 1 compares {STATISTIC_GLOBAL_AF} with {STATISTIC_GROUP_MAX_AF}; "
              f"configured statistics are {sorted(statistics)}.", file=sys.stderr)
        return 2
    if len(configurations) != 2:
        print(f"The paired comparison expects exactly two configurations, "
              f"found {len(configurations)}.", file=sys.stderr)
        return 2

    causal_by_key: dict[str, str] = {}
    if args.causal_manifest:
        causal_path = Path(args.causal_manifest)
        if not causal_path.is_file():
            print(f"Missing causal manifest: {causal_path}", file=sys.stderr)
            return 2
        for row in read_manifest(causal_path):
            causal_by_key[row["variant_key"]] = row["causal_variant_id"]
        print(f"Causal variants tracked: {len(causal_by_key)}")

    group_policy = GroupMaxPolicy.from_config(config)
    # An augmentation condition measures a group the configured rule deliberately excludes, so
    # it needs a widened policy or its curve would be flat by construction. The widening is
    # local to this run and the configured rule is not mutated; both policies are recorded.
    base_group_policy = group_policy
    if reference_condition is not None and reference_condition.mode == MODE_AUGMENTED_GROUP:
        group_policy = augmented_group_max_policy(group_policy, reference_condition.group)
        print(f"AUGMENTED group-max for {reference_condition.condition_id}: "
              f"{list(base_group_policy.included_groups)} + [{reference_condition.group}]. "
              "The six-group rule itself is unchanged and every other condition still reads it.")
    # Primary first. Sensitivity policies are reported beside the primary result,
    # never in place of it.
    policies = MissingnessPolicy.all_from_config(config)
    primary_policy = policies[0]
    min_alt = int(config["variants"]["min_alt_genotype_count"])
    snv_only = config["variants"]["classes"] == ["SNV"]

    # One burden table per policy: the policies are independent analyses of the
    # same variants, so keeping them in separate tables makes it impossible for
    # one to contaminate the other's counts.
    tables = {
        policy.policy_id: BurdenTable(
            (row["background_id"] for row in backgrounds),
            (item["id"] for item in configurations),
        )
        for policy in policies
    }
    excluded = Counter()
    n_variants = 0
    n_matched = 0
    n_global_above_group_max = 0
    detail_background = layer1.get("detail_background_id") or backgrounds[0]["background_id"]
    detail_rows: list[dict[str, Any]] = []
    contig_coverage: list[dict[str, Any]] = []
    causal_records: list[dict[str, Any]] = []
    candidate_keys: dict[tuple[str, str, str], list[tuple[str, int, str, str]]] = defaultdict(list)
    policy_by_id = {policy.policy_id: policy for policy in policies}
    # Arm C is exported under the primary policy only: with no frequency criterion
    # applied there is nothing for a missingness policy to change, so a second copy
    # would be identical and would double the files.
    write_no_frequency = bool(getattr(args, "write_no_frequency_vcfs", False))
    primary_policy_id = primary_policy.policy_id
    # Namespaced per run, not a fixed shared path. Concurrent invocations write
    # `<work>/<contig>/panel_positions.tsv` for bcftools --regions-file, and a fixed path
    # means parallel workers overwrite each other's region list mid-query -- which is exactly
    # how the first parallel filter attempt failed. The output directory is unique per
    # (level, disease), so deriving the work directory from it makes collisions impossible.
    work_dir = (root / "data/interim/layer1_work"
                / hashlib.sha256(str(output_dir.resolve()).encode()).hexdigest()[:16])

    for contig, cache, panel in usable:
        samples = vcf_samples(cache)
        unknown = set(samples) - set(background_of_sample)
        if unknown:
            print(f"{contig}: cache contains samples outside the frozen manifest: "
                  f"{sorted(unknown)}", file=sys.stderr)
            return 1

        records = list(cache_variants(cache, samples, min_alt))
        analysed = []
        for chrom, pos, ref, alt, carrier_ids, zygosities in records:
            if snv_only and not is_snv(ref, alt):
                excluded["not_snv"] += 1
                continue
            # Restrict carriage to the selected backgrounds. A variant only carried by an
            # excluded background is not analysed at all, which is what keeps its candidate
            # set and burden row from being produced.
            carrier_ids = [s for s in carrier_ids if s in selected_samples]
            if not carrier_ids:
                excluded["no_carrier"] += 1
                continue
            analysed.append((chrom, pos, ref, alt, carrier_ids, zygosities))

        annotations = annotate_from_panel(
            panel, [(chrom, pos) for chrom, pos, *_ in analysed], config, work_dir / contig
        )

        # Matched-N: the downsampled component counts for THIS contig only, restricted to the
        # variants actually under analysis. Loaded per contig so a 23-million-row panel never
        # has to be held in memory at once.
        component_counts = None
        if args.component_panel_dir:
            wanted = {variant_key(chrom, pos, ref, alt)
                      for chrom, pos, ref, alt, *_ in analysed}
            component_counts = load_component_counts(
                Path(args.component_panel_dir), contig, args.component_level, wanted,
                group=(reference_condition.group if reference_condition else None),
                expected_case_set=args.component_case_set)

        contig_variants = 0
        contig_matched = 0
        for chrom, pos, ref, alt, carrier_ids, zygosities in analysed:
            key = variant_key(chrom, pos, ref, alt)
            annotation = annotations.get(key, FrequencyAnnotation.absent())
            # The reference-perturbation seam. This is the ONLY place the reference
            # evidence is altered, and it happens before `evaluate` sees it, so the
            # frequency rule below is unchanged and unaware. With no condition
            # requested this is a no-op and `annotation` is the same object.
            if reference_condition is not None:
                annotation = apply_reference_condition(
                    annotation, reference_condition,
                    groups=all_groups, variant_key=key,
                    component_counts=component_counts)
            n_variants += 1
            contig_variants += 1
            if annotation.matched:
                n_matched += 1
                contig_matched += 1

            decisions = {
                policy.policy_id: {
                    item["id"]: evaluate(
                        annotation,
                        item["statistic"],
                        float(item["threshold"]),
                        group_policy,
                        policy,
                    )
                    for item in configurations
                }
                for policy in policies
            }
            # Keyed by statistic as well as by configuration id: the two happen to
            # share names today, and relying on that would break the moment a
            # second configuration used the same statistic with another threshold.
            by_statistic = {
                item["statistic"]: decisions[primary_policy.policy_id][item["id"]]
                for item in configurations
            }
            global_decision = by_statistic[STATISTIC_GLOBAL_AF]
            group_max_decision = by_statistic[STATISTIC_GROUP_MAX_AF]
            if group_max_decision.is_candidate and not global_decision.is_candidate:
                n_global_above_group_max += 1

            causal_id = causal_by_key.get(key)
            for sample in carrier_ids:
                background_id = background_of_sample[sample]
                for policy_id, per_configuration in decisions.items():
                    for configuration_id, decision in per_configuration.items():
                        tables[policy_id].add(
                            background_id, configuration_id, decision.status, decision.is_candidate
                        )
                        if decision.is_candidate:
                            candidate_keys[
                                (background_id, policy_id, configuration_id)
                            ].append((chrom, pos, ref, alt))
                    # Arm C: every analysis-eligible variant this background
                    # carries, with no frequency criterion applied at all. Recorded
                    # once per policy-configuration pass, so it is added only on the
                    # first configuration to avoid duplicates.
                    if write_no_frequency and policy_id == primary_policy_id:
                        candidate_keys[
                            (background_id, policy_id, NO_FREQUENCY_ID)
                        ].append((chrom, pos, ref, alt))
                        if causal_id is not None:
                            causal_records.append(
                                {
                                    "background_id": background_id,
                                    "causal_variant_id": causal_id,
                                    "variant_key": key,
                                    "policy_id": policy_id,
                                    "policy_role": policy_by_id[policy_id].role,
                                    "configuration_id": configuration_id,
                                    "af_status": decision.status,
                                    "retained": int(decision.is_candidate),
                                }
                            )
                if background_id == detail_background:
                    detail_rows.append(
                        {
                            "background_id": background_id,
                            "variant_key": key,
                            "zygosity": zygosities[sample],
                            "gnomad_matched": int(annotation.matched),
                            "filter_pass": "" if annotation.filter_pass is None else int(annotation.filter_pass),
                            # What the panel reports, which is not always what the
                            # filter used: a non-PASS record carries a frequency
                            # that is deliberately not treated as evidence.
                            "panel_global_af": "" if annotation.global_af is None else annotation.global_af,
                            "global_af_used": "" if global_decision.af is None else global_decision.af,
                            "global_af_status": global_decision.status,
                            "candidate_global_af": int(global_decision.is_candidate),
                            "group_max_af_used": "" if group_max_decision.af is None else group_max_decision.af,
                            "group_max_group": group_max_decision.group_max_group or "",
                            "n_groups_observed": group_max_decision.n_groups_observed,
                            "group_max_af_status": group_max_decision.status,
                            "candidate_group_max_af": int(group_max_decision.is_candidate),
                            **{
                                f"candidate_{configuration_id}__{policy_id}": int(
                                    decision.is_candidate
                                )
                                for policy_id, per_configuration in decisions.items()
                                for configuration_id, decision in per_configuration.items()
                            },
                        }
                    )

        contig_coverage.append(
            {
                "contig": contig,
                "n_variants_analysed": contig_variants,
                "n_matched_in_panel": contig_matched,
                "panel": str(panel.relative_to(root)),
            }
        )
        print(f"  {contig}: {contig_variants} coding SNVs analysed, "
              f"{contig_matched} matched in the panel")

    output_dir.mkdir(parents=True, exist_ok=True)
    _write_burden(output_dir, tables, policies, backgrounds, n_global_above_group_max, usable)
    _write_policy_summary(output_dir, tables, policies, backgrounds, configurations)
    _write_status(output_dir, tables, policies)
    comparisons = _write_paired(
        output_dir, tables, policies, group_of_background, configurations
    )
    _write_group_ratios(output_dir, tables, policies, group_of_background, configurations)
    _write_detail(output_dir, detail_rows, detail_background, policies, configurations)
    if causal_by_key:
        _write_causal_retention(
            output_dir, causal_records, tables, policies, backgrounds, configurations
        )
    _copy_extraction_stats(output_dir, cache_dir, [contig for contig, _, _ in usable])

    if args.write_candidate_vcfs:
        vcf_policy = args.vcf_policy or primary_policy.policy_id
        if vcf_policy not in tables:
            print(f"Unknown --vcf-policy {vcf_policy!r}; known: {sorted(tables)}", file=sys.stderr)
            return 2
        _write_candidate_vcfs(
            Path(args.write_candidate_vcfs).resolve(), candidate_keys, vcf_policy,
            backgrounds, configurations, usable, work_dir, root,
        )

    provenance_path = output_dir / "run_provenance.json"
    provenance_path.write_text(
        json.dumps(
            {
                "config_id": config["config_id"],
                "generated": provenance.today(),
                "command": " ".join([Path(sys.argv[0]).name, *sys.argv[1:]]),
                "git": git_provenance(root),
                "tools": tool_versions(),
                "genome_build": config["genome"]["build"],
                "contigs_analysed": [contig for contig, _, _ in usable],
                "contigs_requested": list(requested),
                "contigs_without_cache": missing_cache,
                "contigs_without_panel": missing_panel,
                "genome_wide": sorted(contig for contig, _, _ in usable)
                == sorted(config["genome"]["analysis_contigs"]),
                "coverage": contig_coverage,
                "frequency": {
                    "dataset": config["frequency"]["dataset"],
                    "version": config["frequency"]["version"],
                    "threshold": config["frequency"]["threshold"],
                    "use_filtered_records": config["frequency"]["use_filtered_records"],
                    "group_max_included_groups": list(group_policy.included_groups),
                    "group_max_excluded_groups": list(group_policy.excluded_groups),
                    "group_max_configured_included_groups": list(
                        base_group_policy.included_groups),
                    "group_max_was_augmented": (
                        group_policy.included_groups != base_group_policy.included_groups),
                    "missingness_policy_primary": primary_policy.policy_id,
                    "missingness_policies": [
                        {
                            "policy_id": policy.policy_id,
                            "role": policy.role,
                            "actions": dict(policy.actions),
                        }
                        for policy in policies
                    ],
                },
                "region_definition_id": config["variants"]["region"]["definition_id"],
                "callable_regions_applied": config["callable_regions"]["apply"],
                "resource_manifest_sha256": provenance.sha256_file(
                    root / provenance.MANIFEST_RELPATH
                ),
                "resource_manifest_rows": {
                    resource_id: row["sha256"]
                    for resource_id, row in provenance.read_manifest(root).items()
                },
                "totals": {
                    "n_variant_records_analysed": n_variants,
                    "n_matched_in_panel": n_matched,
                    "match_rate": round(n_matched / n_variants, 6) if n_variants else None,
                    "n_global_af_above_group_max": n_global_above_group_max,
                    "excluded_from_analysis": dict(excluded),
                },
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    rate = f" ({n_matched / n_variants:.2%})" if n_variants else ""
    print(f"\n{n_variants} variant records analysed over {len(usable)} contig(s); "
          f"{n_matched} matched in the panel{rate}")
    print(f"Variants where the global filter is stricter than group-max: "
          f"{n_global_above_group_max}")
    for policy in policies:
        print(f"\nPolicy {policy.policy_id} ({policy.role}) — median per group:")
        table = tables[policy.policy_id]
        for comparison in paired_comparison(
            table, group_of_background, configurations[0]["id"], configurations[1]["id"]
        ):
            print(f"  {comparison.group}: carried {comparison.median_carried:.0f}, "
                  f"{comparison.configuration_a} {comparison.median_candidates_a:.0f} -> "
                  f"{comparison.configuration_b} {comparison.median_candidates_b:.0f} "
                  f"(delta {comparison.median_delta:+.0f})")
    del comparisons
    print(f"\nOutputs: {display(output_dir, root)}")
    if not json.loads(provenance_path.read_text(encoding="utf-8"))["genome_wide"]:
        print("NOTE: this is a partial run; contigs_analysed in run_provenance.json "
              "records exactly which contigs it covers.")
    return 0


def _write_burden(
    output_dir: Path, tables, policies, backgrounds, n_global_above, usable
) -> None:
    """Long-format burden: one row per background x policy x configuration.

    Long rather than wide because it is the shape the figures and the
    genome-wide run both consume unchanged; the wide per-sample view the
    Layer-1B specification asks for is written separately by
    ``_write_policy_summary``.
    """
    metadata = {row["background_id"]: row for row in backgrounds}
    path = output_dir / "candidate_burden.tsv"
    columns = [
        "background_id", "sample_id", "population", "superpopulation",
        "policy_id", "policy_role", "configuration_id",
        "n_carried_coding_snv", "n_candidates", "candidate_fraction", "n_contigs",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for policy in policies:
            for row in tables[policy.policy_id].rows():
                background = metadata[row.background_id]
                writer.writerow(
                    {
                        "background_id": row.background_id,
                        "sample_id": background["sample_id"],
                        "population": background["population"],
                        "superpopulation": background["superpopulation"],
                        "policy_id": policy.policy_id,
                        "policy_role": policy.role,
                        "configuration_id": row.configuration_id,
                        "n_carried_coding_snv": row.n_carried,
                        "n_candidates": row.n_candidates,
                        "candidate_fraction": ""
                        if row.candidate_fraction is None
                        else f"{row.candidate_fraction:.6f}",
                        "n_contigs": len(usable),
                    }
                )
    (output_dir / "diagnostics.tsv").write_text(
        "metric\tvalue\nn_global_af_above_group_max\t" f"{n_global_above}\n", encoding="utf-8"
    )


def _write_policy_summary(output_dir: Path, tables, policies, backgrounds, configurations) -> None:
    """One row per background, both policies side by side.

    Deliberately wide: the Layer-1B question is a within-background comparison
    of two policies, and putting the four counts on one line is what makes the
    retain-on-missing floor visible by eye.
    """
    metadata = {row["background_id"]: row for row in backgrounds}
    by_role = {policy.role: policy for policy in policies}
    if "sensitivity" not in by_role:
        return
    primary, sensitivity = by_role["primary"], by_role["sensitivity"]
    short = {"global_af": "global", "group_max_af": "groupmax"}
    columns = [
        "background_id", "sample_id", "population", "superpopulation",
        "n_carried_coding_snv",
        "n_candidates_global_primary", "n_candidates_groupmax_primary",
        "n_candidates_global_sensitivity", "n_candidates_groupmax_sensitivity",
        "n_candidates_global_unusable", "n_candidates_groupmax_unusable",
        "unusable_share_global", "unusable_share_groupmax",
    ]
    path = output_dir / "burden_by_policy.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for background_id in tables[primary.policy_id].background_ids:
            background = metadata[background_id]
            record: dict[str, Any] = {
                "background_id": background_id,
                "sample_id": background["sample_id"],
                "population": background["population"],
                "superpopulation": background["superpopulation"],
            }
            for item in configurations:
                name = short.get(item["id"], item["id"])
                primary_row = tables[primary.policy_id].row(background_id, item["id"])
                sensitivity_row = tables[sensitivity.policy_id].row(background_id, item["id"])
                record["n_carried_coding_snv"] = primary_row.n_carried
                record[f"n_candidates_{name}_primary"] = primary_row.n_candidates
                record[f"n_candidates_{name}_sensitivity"] = sensitivity_row.n_candidates
                # The difference is exactly the candidates that survive the
                # primary policy only because their frequency was unusable.
                unusable = primary_row.n_candidates - sensitivity_row.n_candidates
                record[f"n_candidates_{name}_unusable"] = unusable
                record[f"unusable_share_{name}"] = (
                    f"{unusable / primary_row.n_candidates:.4f}"
                    if primary_row.n_candidates
                    else ""
                )
            writer.writerow(record)


def _write_status(output_dir: Path, tables, policies) -> None:
    """Counts by missing-frequency status, for every status including zeros.

    Zero rows are emitted on purpose: a stable schema means the genome-wide run
    and the figures join against the same set of statuses, and a status that
    disappears from a run is then visibly zero rather than silently absent.
    """
    path = output_dir / "burden_by_status.tsv"
    columns = [
        "background_id", "policy_id", "policy_role", "configuration_id",
        "af_status", "action", "n_carried", "n_candidates",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for policy in policies:
            for row in tables[policy.policy_id].rows():
                for status in ALL_STATUSES:
                    writer.writerow(
                        {
                            "background_id": row.background_id,
                            "policy_id": policy.policy_id,
                            "policy_role": policy.role,
                            "configuration_id": row.configuration_id,
                            "af_status": status,
                            "action": policy.actions[status],
                            "n_carried": row.n_carried_by_status.get(status, 0),
                            "n_candidates": row.n_candidates_by_status.get(status, 0),
                        }
                    )


def _write_paired(output_dir: Path, tables, policies, group_of, configurations):
    path = output_dir / "paired_comparison.tsv"
    columns = [
        "policy_id", "policy_role", "superpopulation",
        "configuration_a", "configuration_b", "n_backgrounds",
        "median_carried", "median_candidates_a", "median_candidates_b",
        "median_delta", "median_ratio",
    ]
    primary_comparisons = []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for policy in policies:
            comparisons = paired_comparison(
                tables[policy.policy_id], group_of,
                configurations[0]["id"], configurations[1]["id"],
            )
            if policy.role == "primary":
                primary_comparisons = comparisons
            for comparison in comparisons:
                writer.writerow(
                    {
                        "policy_id": policy.policy_id,
                        "policy_role": policy.role,
                        "superpopulation": comparison.group,
                        "configuration_a": comparison.configuration_a,
                        "configuration_b": comparison.configuration_b,
                        "n_backgrounds": comparison.n_backgrounds,
                        "median_carried": f"{comparison.median_carried:.1f}",
                        "median_candidates_a": f"{comparison.median_candidates_a:.1f}",
                        "median_candidates_b": f"{comparison.median_candidates_b:.1f}",
                        "median_delta": f"{comparison.median_delta:.1f}",
                        "median_ratio": "" if comparison.median_ratio is None
                        else f"{comparison.median_ratio:.4f}",
                    }
                )
    return primary_comparisons


def _write_group_ratios(output_dir: Path, tables, policies, group_of, configurations) -> None:
    """Between-group burden ratios, per policy and configuration.

    EUR is the denominator only because it is the group these pipelines were
    largely built and validated on; the choice is a reporting convention, not a
    claim that it is the correct baseline.
    """
    path = output_dir / "group_ratios.tsv"
    columns = [
        "policy_id", "policy_role", "configuration_id", "superpopulation",
        "n_backgrounds", "median_carried", "median_candidates",
        "median_candidate_fraction", "ratio_vs_EUR",
    ]
    baseline_group = "EUR"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for policy in policies:
            table = tables[policy.policy_id]
            for item in configurations:
                grouped: dict[str, list] = {}
                for background_id in table.background_ids:
                    row = table.row(background_id, item["id"])
                    grouped.setdefault(group_of[background_id], []).append(row)
                medians = {
                    group: median([row.n_candidates for row in rows])
                    for group, rows in grouped.items()
                }
                baseline = medians.get(baseline_group)
                for group in sorted(grouped):
                    rows = grouped[group]
                    fractions = [
                        row.candidate_fraction for row in rows if row.candidate_fraction is not None
                    ]
                    writer.writerow(
                        {
                            "policy_id": policy.policy_id,
                            "policy_role": policy.role,
                            "configuration_id": item["id"],
                            "superpopulation": group,
                            "n_backgrounds": len(rows),
                            "median_carried": f"{median([r.n_carried for r in rows]):.1f}",
                            "median_candidates": f"{medians[group]:.1f}",
                            "median_candidate_fraction": f"{median(fractions):.6f}" if fractions else "",
                            "ratio_vs_EUR": f"{medians[group] / baseline:.4f}"
                            if baseline else "",
                        }
                    )


def _write_detail(
    output_dir: Path, rows: list[dict[str, Any]], background_id: str, policies, configurations
) -> None:
    path = output_dir / "variant_detail_sample.tsv"
    columns = [
        "background_id", "variant_key", "zygosity", "gnomad_matched", "filter_pass",
        "panel_global_af", "global_af_used", "global_af_status", "candidate_global_af",
        "group_max_af_used", "group_max_group", "n_groups_observed",
        "group_max_af_status", "candidate_group_max_af",
    ] + [
        f"candidate_{item['id']}__{policy.policy_id}"
        for policy in policies
        for item in configurations
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print(f"  per-variant detail for {background_id}: {len(rows)} rows")


def _write_causal_retention(
    output_dir: Path, records, tables, policies, backgrounds, configurations
) -> None:
    """Whether the causal allele survives each filter, beside the burden it hides in.

    Wide on purpose: the Layer-2 question is whether a frequency intervention can
    cut background burden while leaving the causal signal intact, and that is a
    per-pseudo-patient comparison best read on one line.

    `background_burden_*` excludes the causal variant itself, so it is directly
    comparable with the Layer-1 numbers from the un-spiked cache.
    """
    metadata = {row["background_id"]: row for row in backgrounds}
    short = {"global_af": "global", "group_max_af": "groupmax"}
    retained = {
        (r["background_id"], r["policy_id"], r["configuration_id"], r["causal_variant_id"]): r
        for r in records
    }
    causal_ids = sorted({r["causal_variant_id"] for r in records})

    columns = [
        "background_id", "sample_id", "population", "superpopulation",
        "policy_id", "policy_role", "causal_variant_id", "variant_key", "af_status",
        "causal_retained_global", "causal_retained_groupmax",
        "candidate_burden_global", "candidate_burden_groupmax",
        "background_burden_global", "background_burden_groupmax",
    ]
    path = output_dir / "causal_retention.tsv"
    n_lost = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for policy in policies:
            table = tables[policy.policy_id]
            for background_id in table.background_ids:
                background = metadata[background_id]
                for causal_id in causal_ids:
                    row: dict[str, Any] = {
                        "background_id": background_id,
                        "sample_id": background["sample_id"],
                        "population": background["population"],
                        "superpopulation": background["superpopulation"],
                        "policy_id": policy.policy_id,
                        "policy_role": policy.role,
                        "causal_variant_id": causal_id,
                    }
                    for item in configurations:
                        name = short.get(item["id"], item["id"])
                        entry = retained.get(
                            (background_id, policy.policy_id, item["id"], causal_id)
                        )
                        burden = table.row(background_id, item["id"]).n_candidates
                        kept = int(entry["retained"]) if entry else 0
                        if entry is None or not kept:
                            n_lost += 1
                        row["variant_key"] = entry["variant_key"] if entry else ""
                        row["af_status"] = entry["af_status"] if entry else "not_carried"
                        row[f"causal_retained_{name}"] = kept
                        row[f"candidate_burden_{name}"] = burden
                        row[f"background_burden_{name}"] = burden - kept
                    writer.writerow(row)
    print(f"  causal retention: {len(causal_ids)} variant(s) x {len(policies)} policies; "
          f"{n_lost} background/configuration combination(s) lost the causal allele")


# Arm C of the breadth-first POC. Not a third entry in
# frequency.configurations — that block is frozen and the paired comparison
# asserts exactly two members. This is a separate export of the same
# analysis-eligible variants with the frequency step simply not applied.
NO_FREQUENCY_ID = "no_frequency_filter"


def _write_candidate_vcfs(
    output_dir: Path, candidate_keys, policy_id: str, backgrounds, configurations,
    usable, work_dir: Path, root: Path,
) -> None:
    """Write each background's candidate set as a single-sample VCF.

    This is the hand-off to the ranker. Exporting the set this script scored —
    rather than re-deriving it downstream — is what guarantees the ranked variant
    set and the reported candidate burden are the same object.

    One sample per file, because a ranker scores an individual, and the causal
    variant must be present in exactly the backgrounds that carry it.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    sample_of = {row["background_id"]: row["sample_id"] for row in backgrounds}
    # Arm C rides the same export path so its VCFs are produced by identical code:
    # a separate exporter could drift from the one whose exact-allele assertion is
    # what guarantees ranked set == reported burden.
    arms = list(configurations)
    if any(key[2] == NO_FREQUENCY_ID for key in candidate_keys):
        arms = arms + [{"id": NO_FREQUENCY_ID}]
    written = []
    for contig, cache, _ in usable:
        for background_id, sample_id in sample_of.items():
            for item in arms:
                keys = candidate_keys.get((background_id, policy_id, item["id"]), [])
                on_contig = [k for k in keys if k[0] == contig]
                # Filter on the exact variant key, not on position: a
                # --targets-file match is positional, so at a site with two ALT
                # alleles it would export a record that was never scored.
                keys = work_dir / f"{background_id}.{item['id']}.{contig}.keys.txt"
                keys.parent.mkdir(parents=True, exist_ok=True)
                with keys.open("w", encoding="utf-8") as handle:
                    for chrom, pos, ref, alt in sorted(on_contig, key=lambda k: k[1]):
                        handle.write(f"{chrom}:{pos}:{ref}:{alt}\n")
                destination = output_dir / f"{background_id}.{item['id']}.{contig}.vcf.gz"
                awk = (
                    'BEGIN{while((getline line < KEYS) > 0) wanted[line]=1}'
                    '/^#/{print; next}'
                    '{if (($1":"$2":"$4":"$5) in wanted) print}'
                )
                # INFO fields and their header definitions are stripped. The 1kGP
                # panel header declares AC with Number=. where the spec wants
                # Number=A, and htsjdk (which Exomiser uses) refuses to read the
                # file at all — "Unable to read VCF sample identifiers", then
                # "Analysis failed". bcftools tolerates it, so the fault is
                # invisible until a JVM reader touches the file. Nothing
                # downstream needs 1kGP INFO: the ranker needs CHROM/POS/REF/ALT
                # and the genotype.
                strip = subprocess.Popen(
                    ["bcftools", "annotate", "-x", "INFO,^FORMAT/GT",
                     "--output-type", "u", str(cache)],
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                )
                view = subprocess.Popen(
                    ["bcftools", "view", "--samples", sample_id, "--output-type", "v"],
                    stdin=strip.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                )
                strip.stdout.close()
                filtered = subprocess.Popen(
                    ["awk", "-v", f"KEYS={keys}", awk],
                    stdin=view.stdout, stdout=subprocess.PIPE,
                )
                view.stdout.close()
                with destination.open("wb") as sink:
                    compress = subprocess.Popen(["bgzip", "-c"], stdin=filtered.stdout, stdout=sink)
                    filtered.stdout.close()
                    compress.wait()
                codes = [strip.wait(), view.wait(), filtered.wait(), compress.returncode]
                if any(codes):
                    raise RuntimeError(f"{destination.name}: export pipeline exited {codes}")
                subprocess.run(["tabix", "--force", "--preset", "vcf", str(destination)],
                               check=True)
                n = int(subprocess.run(
                    ["bcftools", "index", "--nrecords", str(destination)],
                    check=True, capture_output=True, text=True).stdout.strip())
                if n != len(on_contig):
                    raise RuntimeError(
                        f"{destination.name}: wrote {n} records but scored {len(on_contig)} "
                        "candidates; the exported set does not match the scored set"
                    )
                written.append(destination)
    print(f"  candidate VCFs: {len(written)} written to "
          f"{display(output_dir, root)} (policy {policy_id})")


def _copy_extraction_stats(output_dir: Path, cache_dir: Path, contigs: list[str]) -> None:
    """Carry the extraction/normalization stats of the analysed contigs forward."""
    source = cache_dir / "extraction_stats.tsv"
    destination = output_dir / "normalization_stats.tsv"
    if not source.is_file():
        destination.write_text("contig\tnote\n", encoding="utf-8")
        return
    lines = source.read_text(encoding="utf-8").strip().splitlines()
    header = lines[0]
    wanted = set(contigs)
    kept = [line for line in lines[1:] if line.split("\t", 1)[0] in wanted]
    destination.write_text("\n".join([header, *kept]) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
