#!/usr/bin/env python3
"""Build the coding-region definition from the MANE release.

The Layer-1 variant space is the union of CDS intervals of the transcripts
tagged in ``configs/poc.yaml`` (``variants.region.include_transcript_tags``),
restricted to the configured analysis contigs. Output is a bgzip-compressed,
tabix-indexed, sorted, merged BED, plus a tracked per-contig summary so the
region definition can be inspected without the large files.

    python scripts/build_coding_regions.py
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from equip_rd.config import load_poc_config, load_resources, repo_root  # noqa: E402
from equip_rd import provenance  # noqa: E402
from equip_rd.regions import merge  # noqa: E402

SUMMARY_RELPATH = Path("data/manifests/coding_regions_summary.tsv")


def parse_attributes(field: str) -> dict[str, str]:
    """Parse a GFF3 attribute column into a mapping.

    Repeated keys (``tag=`` may occur more than once) are joined with commas so
    that membership tests see every value.
    """
    attributes: dict[str, str] = {}
    for item in field.rstrip(";").split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[key] = f"{attributes[key]},{value}" if key in attributes else value
    return attributes


def extract_cds_intervals(
    gff_path: Path, tags: set[str], contigs: set[str], feature_type: str
) -> tuple[dict[str, list[tuple[int, int]]], dict[str, int]]:
    """Collect half-open [start, end) CDS intervals per contig.

    Returns the intervals and a counter of records seen/kept/rejected, so that a
    silent zero-match parse cannot pass unnoticed.
    """
    intervals: dict[str, list[tuple[int, int]]] = {}
    stats = {
        "gff_lines": 0,
        "feature_records": 0,
        "kept": 0,
        "skipped_contig": 0,
        "skipped_tag": 0,
        "transcripts": 0,
    }
    transcript_ids: set[str] = set()

    opener = gzip.open if gff_path.suffix == ".gz" else open
    with opener(gff_path, "rt", encoding="utf-8") as handle:  # type: ignore[operator]
        for line in handle:
            stats["gff_lines"] += 1
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != feature_type:
                continue
            stats["feature_records"] += 1
            attributes = parse_attributes(fields[8])
            record_tags = set(attributes.get("tag", "").split(","))
            if not (record_tags & tags):
                stats["skipped_tag"] += 1
                continue
            contig = fields[0]
            if contig not in contigs:
                stats["skipped_contig"] += 1
                continue
            start = int(fields[3]) - 1  # GFF is 1-based inclusive; BED is 0-based half-open
            end = int(fields[4])
            if end <= start:
                raise ValueError(f"Non-positive {feature_type} interval: {line!r}")
            intervals.setdefault(contig, []).append((start, end))
            stats["kept"] += 1
            if transcript_id := attributes.get("transcript_id"):
                transcript_ids.add(transcript_id)

    stats["transcripts"] = len(transcript_ids)
    if stats["kept"] == 0:
        raise ValueError(
            f"No {feature_type} records matched tags {sorted(tags)} on the analysis contigs. "
            "Check variants.region settings in configs/poc.yaml against the MANE release."
        )
    return intervals, stats


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="rebuild even if the BED exists")
    args = parser.parse_args()

    root = repo_root()
    config = load_poc_config(root)
    registry = load_resources(root)
    region = config["variants"]["region"]

    gff = registry[region["source_resource_id"]].local_path()
    if gff is None or not gff.is_file():
        print(f"Missing MANE GFF: {gff}. Run scripts/fetch_resources.py first.", file=sys.stderr)
        return 2

    output = root / region["built_path"]
    if output.is_file() and not args.force:
        print(f"{output.relative_to(root)} already exists; use --force to rebuild.")
        return 0

    contigs = list(config["genome"]["analysis_contigs"])
    tags = set(region["include_transcript_tags"])
    padding = int(region["padding_bp"])

    intervals, stats = extract_cds_intervals(gff, tags, set(contigs), region["feature_type"])

    output.parent.mkdir(parents=True, exist_ok=True)
    raw = output.with_suffix("")  # strip .gz; bgzip writes the compressed form
    summary_rows: list[tuple[str, int, int]] = []
    with raw.open("w", encoding="utf-8") as handle:
        for contig in contigs:  # config order, which is karyotypic
            spans = intervals.get(contig, [])
            if not spans:
                summary_rows.append((contig, 0, 0))
                continue
            merged = merge(spans, padding) if region.get("merge_overlapping", True) else sorted(spans)
            for start, end in merged:
                handle.write(f"{contig}\t{start}\t{end}\n")
            summary_rows.append((contig, len(merged), sum(end - start for start, end in merged)))

    subprocess.run(["bgzip", "--force", str(raw)], check=True)
    subprocess.run(["tabix", "--force", "--preset", "bed", str(output)], check=True)

    total_intervals = sum(row[1] for row in summary_rows)
    total_bp = sum(row[2] for row in summary_rows)

    summary_path = root / SUMMARY_RELPATH
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w", encoding="utf-8") as handle:
        handle.write(
            f"# region_definition_id\t{region['definition_id']}\n"
            f"# source_resource_id\t{region['source_resource_id']}\n"
            f"# transcript_tags\t{','.join(sorted(tags))}\n"
            f"# feature_type\t{region['feature_type']}\n"
            f"# padding_bp\t{padding}\n"
            f"# transcripts\t{stats['transcripts']}\n"
            f"# cds_records_kept\t{stats['kept']}\n"
            f"# build\t{config['genome']['build']}\n"
        )
        handle.write("contig\tn_intervals\tbp\n")
        for contig, count, bp in summary_rows:
            handle.write(f"{contig}\t{count}\t{bp}\n")
        handle.write(f"TOTAL\t{total_intervals}\t{total_bp}\n")

    print(f"Wrote {output.relative_to(root)}")
    print(f"  transcripts:      {stats['transcripts']}")
    print(f"  CDS records kept: {stats['kept']}")
    print(f"  merged intervals: {total_intervals}")
    print(f"  coding bases:     {total_bp} ({total_bp / 1e6:.2f} Mb)")
    print(f"Wrote {summary_path.relative_to(root)}")

    provenance.upsert_manifest(
        root,
        [
            {
                "resource_id": "mane_v1_5_cds_bed",
                "category": "derived",
                "name": registry["mane_v1_5_cds_bed"].spec.get("name", ""),
                "version": registry["mane_v1_5_cds_bed"].spec.get("version", ""),
                "build": config["genome"]["build"],
                "acquire": "derived",
                "layer": 0,
                "source": f"built from {region['source_resource_id']} by scripts/build_coding_regions.py",
                "local_path": str(output.relative_to(root)),
                "size_bytes": output.stat().st_size,
                "sha256": provenance.sha256_file(output),
                "index_local_path": str(output.relative_to(root)) + ".tbi",
                "index_sha256": provenance.sha256_file(Path(str(output) + ".tbi")),
                "retrieval_date": provenance.today(),
                "verification_status": (
                    f"{total_intervals} intervals, {total_bp} bp, {stats['transcripts']} transcripts"
                ),
                "purpose": registry["mane_v1_5_cds_bed"].spec.get("purpose", ""),
            }
        ],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
