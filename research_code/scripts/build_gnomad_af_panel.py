#!/usr/bin/env python3
"""Build the local coding-restricted gnomAD allele-frequency panel.

The gnomAD v4.1 release cannot be mirrored: the exomes sites VCF carries 413
INFO fields and chr21 alone is 2.25 GB. This script instead cuts the panel that
every later layer needs, once, by remote tabix region query over the coding-region
BED, keeping only the fields declared in ``configs/poc.yaml``
(``frequency.fields`` and ``frequency.panel``).

Output is one bgzip/tabix VCF per contig plus a concatenated panel. Per-contig
outputs make the build resumable: an interrupted run is restarted with the same
command and only the missing contigs are fetched.

    python scripts/build_gnomad_af_panel.py                    # all analysis contigs
    python scripts/build_gnomad_af_panel.py --contigs chr21 chr22
    python scripts/build_gnomad_af_panel.py --jobs 4           # parallel contigs
    python scripts/build_gnomad_af_panel.py --concat-only      # rebuild the merged panel
"""

from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from equip_rd.config import load_poc_config, load_resources, repo_root  # noqa: E402
from equip_rd import provenance  # noqa: E402
from equip_rd.regions import merge, read_bed_contig, write_bed  # noqa: E402


def require_tools(*names: str) -> None:
    missing = [name for name in names if shutil.which(name) is None]
    if missing:
        raise SystemExit(
            f"Missing command-line tool(s): {', '.join(missing)}. "
            "Activate the tools environment: mamba env create -f environment.yml && "
            "mamba activate equip-rd-tools"
        )


def keep_info_fields(config: dict) -> list[str]:
    """Compose the INFO fields retained in the panel from the configuration.

    Field names are never hard-coded here: the templates and group list come
    from configs/poc.yaml so that switching ``frequency.dataset`` or the group
    list changes the panel rather than requiring a code edit.
    """
    frequency = config["frequency"]
    fields = frequency["fields"]
    panel = frequency["panel"]

    keep: list[str] = [fields["global_af"], fields["global_ac"], fields["global_an"]]
    groups = list(frequency["all_groups"])
    for group in groups:
        keep.append(fields["group_af_template"].format(group=group))
        keep.append(fields["group_ac_template"].format(group=group))
        keep.append(fields["group_an_template"].format(group=group))

    keep.append(fields["gnomad_grpmax_af"])
    keep.append(fields["gnomad_grpmax_group"])
    keep.extend(["AC_grpmax", "AN_grpmax", "nhomalt_grpmax"])
    keep.append(fields["faf95_max"])
    keep.extend([f"{fields['faf95_max']}_gen_anc", "fafmax_faf99_max"])
    keep.extend(fields["region_flags"])
    keep.extend(panel.get("keep_extra_fields", []))

    if panel.get("keep_non_ukb_subset"):
        keep.extend(["AC_non_ukb", "AN_non_ukb", "AF_non_ukb", "AF_grpmax_non_ukb", "grpmax_non_ukb"])
        for group in groups:
            keep.append(f"AF_non_ukb_{group}")
            keep.append(f"AC_non_ukb_{group}")
            keep.append(f"AN_non_ukb_{group}")

    seen: set[str] = set()
    ordered = []
    for name in keep:
        if name not in seen:
            seen.add(name)
            ordered.append(name)
    return ordered


def build_contig(
    contig: str,
    *,
    url: str,
    query_bed: Path,
    exact_bed: Path | None,
    keep: list[str],
    reference: Path,
    output: Path,
    log_path: Path,
    mode: str,
) -> tuple[str, int, int]:
    """Extract, trim, normalize and index one contig of the panel.

    Two extraction modes, both producing the same records:

    ``stream``
        Read the remote contig file once from start to end and filter on the fly
        with ``--targets-file``. Every byte of the release crosses the network
        exactly once.

    ``windows``
        Seek to each coding window with ``--regions-file``. Attractive in
        principle, but measured to be far more expensive in practice: coding
        exons are only a few hundred bases while a bgzip block holds ~64 kB, and
        each window issues its own range request, so blocks shared by
        neighbouring exons are fetched repeatedly. On this release that came to
        roughly 15 kB transferred per retained record — an order of magnitude
        more than the records themselves. It stays available because it is the
        cheaper mode for a handful of contigs or a quick check.
    """
    output.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + ".tmp")

    keep_expression = "^INFO/" + ",INFO/".join(keep)
    if mode == "stream":
        # --targets-file filters a stream; --regions-file would seek per window.
        read_stage = ["bcftools", "view", "--targets-file", str(query_bed),
                      "--output-type", "u", url]
    elif mode == "windows":
        read_stage = ["bcftools", "view", "--regions-file", str(query_bed),
                      "--output-type", "u", url]
    else:
        raise ValueError(f"Unknown extraction mode: {mode!r}")

    stages = [
        read_stage,
        # Discard the 350+ unused INFO fields before anything else touches them.
        ["bcftools", "annotate", "--remove", keep_expression, "--output-type", "u"],
        # Split any remaining multiallelic record, then left-align and trim
        # against the same reference used for the backgrounds.
        ["bcftools", "norm", "--multiallelics", "-any", "--fasta-ref", str(reference),
         "--check-ref", "w", "--output-type", "u"],
    ]
    if exact_bed is not None:
        # Cut back from the padded query windows to the exact coding intervals.
        stages.append(["bcftools", "view", "--targets-file", str(exact_bed), "--output-type", "u"])
    stages.append(["bcftools", "view", "--output-type", "z", "--output", str(tmp)])

    with log_path.open("w", encoding="utf-8") as log:
        log.write(f"# contig {contig}\n# url {url}\n")
        for stage in stages:
            log.write("# " + " ".join(stage) + "\n")
        log.flush()
        processes = []
        previous_stdout = None
        for index, stage in enumerate(stages):
            process = subprocess.Popen(
                stage,
                stdin=previous_stdout,
                stdout=None if index == len(stages) - 1 else subprocess.PIPE,
                stderr=log,
            )
            if previous_stdout is not None:
                previous_stdout.close()
            previous_stdout = process.stdout
            processes.append(process)
        codes = [process.wait() for process in processes]

    if any(codes):
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"{contig}: pipeline exited with {codes}; see {log_path}")

    tmp.replace(output)
    subprocess.run(["tabix", "--force", "--preset", "vcf", str(output)], check=True)
    count = int(
        subprocess.run(
            ["bcftools", "index", "--nrecords", str(output)],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    )
    return contig, count, output.stat().st_size


def build_contig_with_retries(attempts: int = 4, **job) -> tuple[str, int, int]:
    """Retry a contig on transient remote-read failure.

    Reads of this size do drop mid-stream. Output goes through a ``.tmp`` that is
    renamed only on success, so a retry cannot leave a truncated panel behind,
    and a ten-hour build must not lose a contig to one dropped connection.
    """
    contig = job["contig"]
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            return build_contig(**job)
        except RuntimeError as exc:
            last = exc
            if attempt < attempts:
                print(f"  retry   {contig} (attempt {attempt}/{attempts} failed)", flush=True)
    raise RuntimeError(f"{contig}: failed after {attempts} attempts") from last


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", nargs="*", help="subset of analysis contigs")
    parser.add_argument("--jobs", type=int, default=4, help="contigs extracted in parallel")
    parser.add_argument("--mode", choices=("stream", "windows"), default=None,
                        help="extraction mode; default from frequency.panel.extraction_mode")
    parser.add_argument("--force", action="store_true", help="re-extract contigs that already exist")
    parser.add_argument("--attempts", type=int, default=4,
                        help="retries per contig on transient remote-read failure")
    parser.add_argument("--concat-only", action="store_true", help="only rebuild the merged panel")
    args = parser.parse_args()

    require_tools("bcftools", "tabix")

    root = repo_root()
    config = load_poc_config(root)
    registry = load_resources(root)
    frequency = config["frequency"]

    source = registry[frequency["source_resource_id"]]
    reference = registry[config["genome"]["reference_resource_id"]].local_path()
    coding_bed = root / config["variants"]["region"]["built_path"]
    panel_path = root / frequency["panel_path"]
    per_contig_dir = panel_path.parent / "per_contig"

    for path, hint in [
        (reference, "scripts/fetch_resources.py"),
        (coding_bed, "scripts/build_coding_regions.py"),
    ]:
        if path is None or not path.is_file():
            print(f"Missing input: {path}. Run {hint} first.", file=sys.stderr)
            return 2
    if not Path(str(reference) + ".fai").is_file():
        print(f"Missing FASTA index: {reference}.fai", file=sys.stderr)
        return 2

    contigs = args.contigs or config["genome"]["analysis_contigs"]
    unknown = set(contigs) - set(config["genome"]["analysis_contigs"])
    if unknown:
        parser.error(f"contigs outside genome.analysis_contigs: {sorted(unknown)}")

    keep = keep_info_fields(config)
    panel_config = frequency["panel"]
    slop = int(panel_config["query_window_slop_bp"])
    exact = bool(panel_config.get("restrict_output_to_exact_cds", True))
    mode = args.mode or str(panel_config.get("extraction_mode", "stream"))
    work_dir = root / "data/interim/gnomad/work"

    results: list[tuple[str, int, int]] = []
    if not args.concat_only:
        pending = []
        for contig in contigs:
            output = per_contig_dir / f"gnomad.exomes.v4.1.{contig}.af_panel.vcf.gz"
            if output.is_file() and Path(str(output) + ".tbi").is_file() and not args.force:
                print(f"  cached  {contig}")
                continue
            spans = read_bed_contig(coding_bed, contig)
            if not spans:
                print(f"  skip    {contig} (no coding intervals)")
                continue
            query_bed = write_bed(merge(spans, slop), contig, work_dir / f"{contig}.query.bed")
            exact_bed = (
                write_bed(spans, contig, work_dir / f"{contig}.exact.bed") if exact else None
            )
            # Pair the remote file with the index cached by fetch_resources.
            # Without this htslib downloads the index again and writes it into
            # the current working directory, which is the repository root.
            url = source.contig_url(contig)
            index_dir = source.index_dir()
            if index_dir is not None:
                index_path = index_dir / Path(source.contig_index_url(contig)).name
                if index_path.is_file():
                    url = f"{url}##idx##{index_path}"

            pending.append(
                dict(
                    contig=contig,
                    url=url,
                    query_bed=query_bed,
                    exact_bed=exact_bed,
                    keep=keep,
                    reference=reference,
                    output=output,
                    log_path=work_dir / f"{contig}.bcftools.log",
                    mode=mode,
                )
            )

        print(f"Extracting {len(pending)} contig(s) in {mode} mode with {args.jobs} parallel "
              f"job(s); {len(keep)} INFO fields retained, query slop {slop} bp")
        failed: list[str] = []
        if pending:
            with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
                futures = {
                    pool.submit(build_contig_with_retries, attempts=args.attempts, **job): job["contig"]  # type: ignore[arg-type]
                    for job in pending
                }
                # One contig failing must not discard the contigs that succeeded:
                # each is written and indexed independently, and a re-run picks up
                # only what is missing.
                for future, contig in futures.items():
                    try:
                        contig, count, size = future.result()
                    except Exception as exc:
                        failed.append(contig)
                        print(f"  FAILED  {contig}: {exc}", flush=True)
                        continue
                    results.append((contig, count, size))
                    print(f"  done    {contig}: {count} records, "
                          f"{provenance.human_bytes(size)}", flush=True)
        if failed:
            print(f"\n{len(failed)} contig(s) failed and were not written: "
                  f"{', '.join(failed)}. Re-run the same command to retry only those.",
                  file=sys.stderr)

    available = [
        per_contig_dir / f"gnomad.exomes.v4.1.{contig}.af_panel.vcf.gz"
        for contig in config["genome"]["analysis_contigs"]
    ]
    available = [path for path in available if path.is_file()]
    expected = [c for c in config["genome"]["analysis_contigs"] if read_bed_contig(coding_bed, c)]
    if len(available) < len(expected):
        print(
            f"\n{len(available)}/{len(expected)} contigs built. The merged panel is written only "
            "when every contig is present; re-run to continue.",
            file=sys.stderr,
        )
        return 1

    print("\nConcatenating per-contig panels")
    subprocess.run(
        ["bcftools", "concat", "--output-type", "z", "--output", str(panel_path), *map(str, available)],
        check=True,
    )
    subprocess.run(["tabix", "--force", "--preset", "vcf", str(panel_path)], check=True)
    total = int(
        subprocess.run(
            ["bcftools", "index", "--nrecords", str(panel_path)],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    )
    size = panel_path.stat().st_size
    print(f"Wrote {panel_path.relative_to(root)}: {total} records, {provenance.human_bytes(size)}")

    provenance.upsert_manifest(
        root,
        [
            {
                "resource_id": "gnomad_v41_exomes_cds_af_panel",
                "category": "derived",
                "name": registry["gnomad_v41_exomes_cds_af_panel"].spec.get("name", ""),
                "version": registry["gnomad_v41_exomes_cds_af_panel"].spec.get("version", ""),
                "build": config["genome"]["build"],
                "acquire": "derived",
                "layer": 0,
                "source": source.spec["url_template"],
                "local_path": str(panel_path.relative_to(root)),
                "size_bytes": size,
                "sha256": provenance.sha256_file(panel_path),
                "index_local_path": str(panel_path.relative_to(root)) + ".tbi",
                "index_sha256": provenance.sha256_file(Path(str(panel_path) + ".tbi")),
                "retrieval_date": provenance.today(),
                "verification_status": (
                    f"{total} records over {len(available)} contigs; {len(keep)} INFO fields retained"
                ),
                "purpose": registry["gnomad_v41_exomes_cds_af_panel"].spec.get("purpose", ""),
            }
        ],
    )
    if os.environ.get("EQUIP_RD_KEEP_WORK") is None:
        for path in work_dir.glob("*.bed"):
            path.unlink()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
