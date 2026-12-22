"""gnomAD v4.1 lookups used to decide the frequency filter for the variants a genome carries.

`annotate_from_panel` and `fafmax_lookup` are the paper's functions (research_code/scripts/run_layer1.py and
research_code/scripts/it3/frequency_tables.py), unchanged except that the panel path and the bcftools executable are
arguments. They read the same INFO fields from the slim per-chromosome tables (tools/make_gnomad_slim.sh) as from
the full panel, so the decisions are identical.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from equip_rd.frequency import FrequencyAnnotation
from equip_rd.variants import variant_key


def annotate_from_panel(panel: Path, positions: list[tuple[str, int]], config: dict, work_dir: Path,
                        bcftools: str = "bcftools") -> dict[str, FrequencyAnnotation]:
    if not positions:
        return {}
    fields = config["frequency"]["fields"]
    groups = list(config["frequency"]["all_groups"])
    columns = ["%CHROM", "%POS", "%REF", "%ALT", "%FILTER",
               f"%INFO/{fields['global_af']}", f"%INFO/{fields['global_ac']}",
               f"%INFO/{fields['global_an']}"]
    per_group = ("group_af_template", "group_an_template", "group_ac_template")
    for group in groups:
        for template in per_group:
            columns.append("%INFO/" + fields[template].format(group=group))

    work_dir.mkdir(parents=True, exist_ok=True)
    regions = work_dir / "panel_positions.tsv"
    with regions.open("w", encoding="utf-8") as handle:
        for chrom, pos in sorted(set(positions), key=lambda p: (p[0], p[1])):
            handle.write(f"{chrom}\t{pos}\n")

    output = subprocess.run([bcftools, "query", "--format", "\t".join(columns) + "\n", "--regions-file", str(regions),
                             str(panel)], check=True, capture_output=True, text=True).stdout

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
        first = 8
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
            matched=True, filter_pass=cells[4] == "PASS", global_af=number(cells[5]),
            global_ac=None if ac is None else int(ac), global_an=None if an is None else int(an),
            group_af=group_af, group_an=group_an, group_ac=group_ac)
    return annotations


def fafmax_lookup(panel: Path, positions: list[tuple[str, int]], work: Path, bcftools: str = "bcftools") -> dict[str, float | None]:
    reg = work / "faf_positions.tsv"
    reg.write_text("".join(f"{c}\t{p}\n" for c, p in sorted(set(positions))))
    out = subprocess.run([bcftools, "query", "-R", str(reg), "-f", "%CHROM\t%POS\t%REF\t%ALT\t%fafmax_faf95_max\n",
                          str(panel)], capture_output=True, text=True, check=True).stdout
    res = {}
    for line in out.splitlines():
        c, p, r, a, f = line.split("\t")
        res[variant_key(c, int(p), r, a)] = None if f in (".", "") else float(f)
    return res
