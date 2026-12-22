#!/usr/bin/env python3
"""Iteration 2, stage 1: build and gate a harmonised callable analysis region.

WHAT THIS CAN AND CANNOT DO, established empirically before writing any mask
=========================================================================
The frozen study's backgrounds come from the 1000 Genomes 30x **phased** panel
(``##source=shapeit4.2.2``). Across all 22 cached contigs, 154,436 records carry **zero** no-call
genotypes, the FILTER column is empty on every record, and the only FORMAT field is GT. Phasing
produces a complete genotype matrix, so this source cannot distinguish

    "no variant observed"   from   "this locus was not reliably callable"

at the per-sample level, even in principle. No coverage threshold can be recovered from it, and
inventing one would be exactly the arbitrary mask the iteration brief forbids.

What is available and authoritative is a **reference-intrinsic difficulty mask**: the GIAB genome
stratifications union of low-mappability and segmental-duplication regions (v3.6, GRCh38). It is
published, versioned, sample-independent and callset-independent, which is also the property needed
later: a per-sample coverage mask from one sequencing platform would not transfer to a cohort
generated on another, whereas a reference-intrinsic region definition does.

The four categories the brief asks to separate therefore resolve as:

  A. source-specific callable region   NOT AVAILABLE from the phased panel. Needs the NYGC
                                       unphased recalibrated callset (retains FILTER and no-calls)
                                       or per-sample gVCFs. Neither is pinned.
  B. common/harmonised analysis region MANE CDS +/- retain_window_slop_bp, minus the GIAB union.
                                       Built here. Shared by every sample and every platform.
  C. biological absence of variation   absence at a locus inside region B.
  D. technical absence of observation  any locus outside region B is not evidence of absence.
                                       Within B, per-sample D remains unresolved because A is
                                       unavailable.

So this stage delivers B, C and a region-level D. Per-sample D is explicitly out of reach with the
current source and is reported as such rather than approximated.

    uv run python scripts/build_callable_harmonised_region.py
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from equip_rd.callable_regions import contains, subtract  # noqa: E402
from equip_rd.regions import merge, read_bed, total_bp  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results/generated/iteration2_scaleup/callable"
BED_DIR = ROOT / "data/interim/iteration2_scaleup/callable"

# Certified sizes from the frozen study's coverage gate. Reproducing them from the tracked BED
# proves the coordinate convention here matches the frozen analysis exactly; a half-open/closed
# mistake or an off-by-one in the padding shows up immediately as a different total.
FROZEN_CDS_SLOP50_BP = 50_464_806
FROZEN_BARE_CDS_BP = 32_106_873

CONTIGS = [f"chr{i}" for i in range(1, 23)]
BCFTOOLS = str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools")


def load_config() -> dict:
    with (ROOT / "configs/poc.yaml").open() as handle:
        return yaml.safe_load(handle)


def build(config: dict) -> dict:
    slop = int(config["backgrounds"]["extraction"]["retain_window_slop_bp"])
    cds_bed = ROOT / config["variants"]["region"]["built_path"]
    giab_bed = ROOT / "data/raw/callable/GRCh38_alllowmapandsegdupregions_v3.6.bed.gz"
    for path in (cds_bed, giab_bed):
        if not path.is_file():
            raise SystemExit(f"missing required input: {path}")

    print(f"  reading {cds_bed.name} and {giab_bed.name} ...")
    cds_all = read_bed(cds_bed)
    giab_all = read_bed(giab_bed)

    per_contig = {}
    bare_total = analysed_total = harmonised_total = excluded_total = 0
    BED_DIR.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []

    for contig in CONTIGS:
        cds = cds_all.get(contig, [])
        if not cds:
            raise SystemExit(f"no CDS intervals for {contig}")
        bare = merge(cds, 0)
        analysed = merge(cds, slop)
        giab = merge(giab_all.get(contig, []), 0)
        harmonised = subtract(analysed, giab)

        # invariants that must hold for every contig
        for start, end in harmonised:
            assert end > start, f"empty interval on {contig}"
        assert harmonised == sorted(harmonised), f"unsorted output on {contig}"
        assert total_bp(harmonised) <= total_bp(analysed), f"mask grew the region on {contig}"

        per_contig[contig] = {
            "bare_cds_bp": total_bp(bare),
            "analysed_bp": total_bp(analysed),
            "harmonised_bp": total_bp(harmonised),
            "excluded_bp": total_bp(analysed) - total_bp(harmonised),
            "excluded_pct": round(100 * (1 - total_bp(harmonised) / total_bp(analysed)), 4),
            "n_intervals_analysed": len(analysed),
            "n_intervals_harmonised": len(harmonised),
        }
        bare_total += total_bp(bare)
        analysed_total += total_bp(analysed)
        harmonised_total += total_bp(harmonised)
        excluded_total += per_contig[contig]["excluded_bp"]
        lines += [f"{contig}\t{s}\t{e}\n" for s, e in harmonised]

    bed_path = BED_DIR / "harmonised_analysis_region.bed"
    bed_path.write_text("".join(lines))
    subprocess.run(["bgzip", "-f", str(bed_path)], check=True,
                   env={"PATH": f"{Path(BCFTOOLS).parent}:/usr/bin:/bin"})
    subprocess.run(["tabix", "-p", "bed", "-f", str(bed_path) + ".gz"], check=True,
                   env={"PATH": f"{Path(BCFTOOLS).parent}:/usr/bin:/bin"})

    return {
        "slop_bp": slop,
        "per_contig": per_contig,
        "bare_cds_bp": bare_total,
        "analysed_bp": analysed_total,
        "harmonised_bp": harmonised_total,
        "excluded_bp": excluded_total,
        "excluded_pct": round(100 * excluded_total / analysed_total, 4),
        "bed": str(bed_path.with_suffix(".bed.gz").relative_to(ROOT)),
    }


def gate_coordinates(built: dict) -> list[str]:
    """Reproduce two certified frozen sizes from the tracked BED."""
    failures = []
    if built["analysed_bp"] != FROZEN_CDS_SLOP50_BP:
        failures.append(f"CDS+/-{built['slop_bp']} is {built['analysed_bp']:,} bp, "
                        f"frozen certified value is {FROZEN_CDS_SLOP50_BP:,}")
    if built["bare_cds_bp"] != FROZEN_BARE_CDS_BP:
        failures.append(f"bare CDS is {built['bare_cds_bp']:,} bp, "
                        f"frozen certified value is {FROZEN_BARE_CDS_BP:,}")
    return failures


def gate_backgrounds(harmonised: dict[str, list[tuple[int, int]]]) -> dict:
    """Retained variant fraction per frozen background, from the frozen cache (read-only)."""
    out: dict[str, dict] = {}
    for contig in CONTIGS:
        vcf = ROOT / f"data/interim/backgrounds/backgrounds.{contig}.coding.vcf.gz"
        proc = subprocess.run(
            [BCFTOOLS, "query", "-f", "%POS\t%CHROM\n", str(vcf)],
            capture_output=True, text=True)
        if proc.returncode != 0:
            proc = subprocess.run([BCFTOOLS, "view", "-H", str(vcf)],
                                  capture_output=True, text=True, check=True)
            positions = [int(line.split("\t")[1]) for line in proc.stdout.splitlines() if line]
        else:
            positions = [int(line.split("\t")[0]) for line in proc.stdout.splitlines() if line]
        spans = harmonised[contig]
        kept = sum(1 for pos in positions if contains(spans, pos - 1))
        out[contig] = {"records": len(positions), "inside_harmonised": kept,
                       "dropped": len(positions) - kept,
                       "retained_pct": round(100 * kept / len(positions), 3) if positions else None}
    total = sum(v["records"] for v in out.values())
    kept = sum(v["inside_harmonised"] for v in out.values())
    return {"per_contig": out, "records": total, "inside_harmonised": kept,
            "dropped": total - kept, "retained_pct": round(100 * kept / total, 3)}


def gate_causal(harmonised: dict[str, list[tuple[int, int]]]) -> dict:
    """Every frozen causal locus must remain inside the harmonised region, or be named."""
    manifest = ROOT / "data/manifests/causal_variants_expansion_20case_v1.tsv"
    rows = list(csv.DictReader(manifest.open(), delimiter="\t"))
    inside, outside = [], []
    for row in rows:
        contig, pos = row["variant_key"].split(":")[0], int(row["variant_key"].split(":")[1])
        (inside if contains(harmonised[contig], pos - 1) else outside).append(
            {"gene": row["gene"], "variant_key": row["variant_key"]})
    return {"n_cases": len(rows), "inside": len(inside), "outside": len(outside),
            "excluded_cases": outside}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-background-gate", action="store_true")
    args = ap.parse_args()

    config = load_config()
    print("stage 1: harmonised callable analysis region")
    built = build(config)
    print(f"  bare CDS          : {built['bare_cds_bp']:,} bp")
    print(f"  CDS +/- {built['slop_bp']} bp     : {built['analysed_bp']:,} bp")
    print(f"  harmonised        : {built['harmonised_bp']:,} bp")
    print(f"  excluded by GIAB  : {built['excluded_bp']:,} bp ({built['excluded_pct']}%)")

    failures = gate_coordinates(built)
    print("\n  GATE coordinate convention (reproduce frozen certified sizes):")
    if failures:
        for f in failures:
            print(f"    FAIL {f}")
    else:
        print(f"    PASS bare CDS = {FROZEN_BARE_CDS_BP:,} and "
              f"CDS+/-50 = {FROZEN_CDS_SLOP50_BP:,}, both exact")

    slop = built["slop_bp"]
    cds_all = read_bed(ROOT / config["variants"]["region"]["built_path"])
    giab_all = read_bed(ROOT / "data/raw/callable/GRCh38_alllowmapandsegdupregions_v3.6.bed.gz")
    harmonised = {c: subtract(merge(cds_all[c], slop), merge(giab_all.get(c, []), 0))
                  for c in CONTIGS}

    causal = gate_causal(harmonised)
    print("\n  GATE causal loci callable:")
    print(f"    {causal['inside']}/{causal['n_cases']} frozen causal variants inside the "
          f"harmonised region")
    for case in causal["excluded_cases"]:
        print(f"    EXCLUDED {case['gene']} {case['variant_key']}")

    backgrounds = None
    if not args.skip_background_gate:
        print("\n  GATE background retention (frozen cache, read-only):")
        backgrounds = gate_backgrounds(harmonised)
        print(f"    {backgrounds['inside_harmonised']:,}/{backgrounds['records']:,} cached "
              f"coding records inside the harmonised region "
              f"({backgrounds['retained_pct']}%)")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report = {
        "generated": "2026-08-19",
        "iteration": "iteration2-scaleup-2026-08-19",
        "parent_freeze": "equip-rd-freeze-2026-08-18b",
        "per_sample_callability_available": False,
        "per_sample_callability_reason":
            "background source is the 1000G 30x SHAPEIT4-phased panel: 0 no-call genotypes across "
            "154,436 cached coding records, FILTER empty on every record, FORMAT is GT only",
        "mask_source": {
            "id": "giab_stratifications_v36_lowmap_segdup",
            "name": "GIAB genome stratifications, GRCh38 low-mappability and segmental duplication union",
            "version": "3.6",
            "kind": "reference-intrinsic difficulty mask, sample- and callset-independent",
            "role": "exclusion",
        },
        "categories": {
            "A_source_specific_callable": "NOT AVAILABLE from the phased panel",
            "B_harmonised_analysis_region": built["bed"],
            "C_biological_absence": "absence at a locus inside region B",
            "D_technical_absence": "any locus outside region B; per-sample D unresolved because A is unavailable",
        },
        "region": built,
        "gate_coordinate_failures": failures,
        "gate_causal": causal,
        "gate_backgrounds": backgrounds,
    }
    (OUT_DIR / "callable_harmonisation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n  wrote {(OUT_DIR / 'callable_harmonisation.json').relative_to(ROOT)}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
