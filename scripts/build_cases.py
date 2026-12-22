#!/usr/bin/env python3
"""Build benchmark cases: one candidate VCF and one phenopacket per disease x genome under a frequency condition.

Each VCF holds the coding SNVs (GRCh38, autosomes) that the genome carries and that the frequency rule keeps at the
threshold, plus the causal variant at the genotype its inheritance requires, if the same rule keeps it. A case whose
causal variant is filtered out gets no VCF: it is a miss for every method (causal_retained = 0 in cases.tsv).
The phenopacket holds the disease's phenotype profile (HPO terms only; no diagnosis, gene or variant).

Writes <out>/cases.tsv (case_id, gene, genome_id, ..., vcf, phenopacket, inheritance_modes), vcfs/, phenopackets/.
Give your method the VCF and phenopacket only (and the inheritance mode if it takes one, as Exomiser did). Identical
inputs share one case_id. The paper's condition is the default: group-maximum rule, 1%, leave-self-out for 1000 Genomes.

    uv run python scripts/build_cases.py --out work/cases_grpmax                       # 1000 Genomes, 36,000 cases
    uv run python scripts/build_cases.py --cohort HGDP --out work/cases_hgdp            # after `make hgdp`
    uv run python scripts/build_cases.py --genes FBN1 CFTR --genomes CEU_NA06984 --out work/demo
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from equip_rd import kit  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cohort", choices=("1000G", "HGDP"), default="1000G")
    ap.add_argument("--rule", default="grpmax", help="grpmax, global, faf95, or the name of your rule in --frequency-dir")
    ap.add_argument("--frequency-dir", default=None, help="your own frequency decision tables (docs/ADDING_A_METHOD.md)")
    ap.add_argument("--threshold", type=float, default=0.01)
    ap.add_argument("--no-leave-self-out", action="store_true", help="1000 Genomes: filter with the genome's own alleles")
    ap.add_argument("--genes", nargs="*", default=None)
    ap.add_argument("--genomes", nargs="*", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    for given, known, what in ((a.genes, set(kit.diseases().gene), "gene"),
                               (a.genomes, set(kit.genomes().genome_id), "genome_id")):
        if given and (unknown := sorted(set(given) - known)):
            ap.error(f"unknown {what}(s): {', '.join(unknown[:5])} (see data/diseases.tsv and data/genomes.tsv; "
                     f"give several as separate arguments)")
    lso = kit.leave_self_out(a.cohort, False if a.no_leave_self_out else None)
    cases = kit.build(a.cohort, a.rule, a.threshold, lso, out, a.genes, a.genomes, freq_dir=a.frequency_dir)
    out.mkdir(parents=True, exist_ok=True)
    cases.to_csv(out / "cases.tsv", sep="\t", index=False)
    n_vcf = cases[cases.case_id != ""].case_id.nunique()
    print(f"{len(cases)} cases ({int((cases.causal_retained == 0).sum())} with the causal variant filtered out); "
          f"{n_vcf} distinct inputs -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
