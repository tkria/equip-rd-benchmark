#!/usr/bin/env python3
"""Select and freeze the iteration-3 disease catalogue (clinvar_expansion_v2, stratified).

Eligibility (all required; no outcome of any kind is read):
  * ClinVar 20260728 P/LP, review status per the frozen layer-2 rule, autosomal SNV, missense or
    nonsense, single gene, absent from ClinVar 20240730 (time split, by ID and by allele);
  * disease OMIM/ORPHA with an unambiguous HPO inheritance mode and >= min_disease_hpo_terms terms;
  * inside the iteration-2 harmonised analysis region; REF equal to the GRCh38 base;
  * exact allele carried by NONE of the 260 iteration-3 backgrounds (120 1KG + 140 HGDP caches);
  * gene not in the frozen bridge catalogue (expansion_20case_v1) or the RUNX1 controls.
Selection (configs/poc.yaml iteration3.catalogue): sha256(VariationID) order; a floor of
min_per_primary_hpo_branch per primary HPO branch first, then fill; per_stratum quota per
inheritance x consequence cell; one gene per disease and one disease per gene.

Writes data/manifests/it3/catalogue_v2/ (causal manifest, per-gene manifests, QC table, summary).
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
from datetime import date
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.config import bcftools, iteration3, load_config  # noqa: E402

spec = importlib.util.spec_from_file_location("cd", ROOT / "scripts/catalogue_diversity.py")
cd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cd)

DATA = ROOT / "data"
CACHES = [
    ("1KG_iteration2", DATA / "interim/iteration2_scaleup/backgrounds/backgrounds.{c}.coding.vcf.gz"),
    ("1KG_pjl_mxl", DATA / "interim/iteration2_scaleup/matched_n_5pop/sasamr/backgrounds/backgrounds.{c}.coding.vcf.gz"),
    ("HGDP_88", DATA / "interim/oceanian_out_of_reference_v1/backgrounds/backgrounds.{c}.coding.vcf.gz"),
    ("HGDP_new_52", DATA / "interim/it3/hgdp_oor_new/backgrounds/hgdp.{c}.coding.vcf.gz"),
]
REGION = DATA / "interim/iteration2_scaleup/callable/harmonised_analysis_region.bed.gz"
FASTA = DATA / "raw/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa"
BRIDGE = DATA / "manifests/causal_variants_expansion_20case_v1.tsv"


def in_region(keys: list[tuple]) -> set[tuple]:
    tb = pysam.TabixFile(str(REGION))
    out = set()
    for k in keys:
        c, p = k[0], int(k[1])
        for _ in tb.fetch(c, p - 1, p):
            out.add(k)
            break
    return out


def carried(keys: list[tuple], bcftools: str, workdir: Path) -> tuple[set[tuple], dict]:
    """Exact alleles carried (any ALT genotype) by any sample in any background cache."""
    pos = workdir / "pool_positions.tsv"
    pos.write_text("".join(f"{c}\t{p}\n" for c, p in sorted({(k[0], int(k[1])) for k in keys})))
    hit, n_samples = set(), {}
    want = set(keys)
    for label, pattern in CACHES:
        for i in range(1, 23):
            f = Path(str(pattern).format(c=f"chr{i}"))
            if not f.exists():
                raise SystemExit(f"missing background cache {f}")
            if label not in n_samples:
                n_samples[label] = len(subprocess.run([bcftools, "query", "-l", str(f)], capture_output=True,
                                                      text=True, check=True).stdout.split())
            q = subprocess.run([bcftools, "query", "-R", str(pos), "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(f)],
                               capture_output=True, text=True, check=True).stdout
            for line in q.splitlines():
                c, p, r, a, *gts = line.split("\t")
                key = (c, p, r, a)
                if key in want and any("1" in g for g in gts):
                    hit.add(key)
    return hit, n_samples


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bcftools", default=bcftools())
    ap.add_argument("--out", default=str(DATA / "manifests/it3/catalogue_v2"))
    args = ap.parse_args()
    cfg_all, cfg = load_config(), iteration3()
    sel = cfg_all["layers"]["layer2_causal_spikein"]["selection"]
    cat = cfg["catalogue"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    old_ids, old_keys = cd.clinvar_keys(DATA / "raw/clinvar/clinvar_20240730.vcf.gz")
    cands = cd.candidates(DATA / "raw/clinvar/clinvar_20260728.vcf.gz", old_ids, old_keys,
                          set(sel["clinical_significance"]), set(sel["review_status"]))
    labels, _top, branches = cd.hpo_graph(DATA / "raw/ontologies/hp_v2026-06-23.json")
    terms, inheritance = cd.annotations(DATA / "raw/ontologies/phenotype_v2026-06-23.hpoa")
    names = {}
    for line in open(DATA / "raw/ontologies/phenotype_v2026-06-23.hpoa"):
        if not line.startswith("#") and not line.startswith("database_id"):
            f = line.split("\t")
            names.setdefault(f[0], f[1])

    # ClinVar record details for the manifest (key, significance, review, conditions)
    detail = {}
    import gzip
    want_ids = {c["vid"] for c in cands}
    with gzip.open(DATA / "raw/clinvar/clinvar_20260728.vcf.gz", "rt") as h:
        for line in h:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] in want_ids:
                d = cd.info(f[7])
                detail[f[2]] = dict(key=(f"chr{f[0]}", f[1], f[3], f[4]), sig=d.get("CLNSIG"), rev=d.get("CLNREVSTAT"),
                                    cond=d.get("CLNDN", ""))

    def moi(db):
        s = inheritance[db]
        return "AD" if (cd.AD in s and cd.AR not in s) else ("AR" if cd.AR in s else None)

    def primary(db):
        cnt = collections.Counter(b for t in terms[db] for b in branches(t))
        if not cnt:
            return None
        m = max(cnt.values())
        return sorted(b for b, v in cnt.items() if v == m)[0]

    bridge_genes = {r["gene"] for r in csv.DictReader(open(BRIDGE), delimiter="\t")} | {"RUNX1"}
    pool, drop = [], collections.Counter()
    for c in cands:
        if c["gene"] in bridge_genes:
            drop["bridge_gene"] += 1
            continue
        for db in c["diseases"]:
            m = moi(db)
            if not m:
                drop["no_unambiguous_inheritance"] += 1
                continue
            if len(terms[db]) < int(sel["min_disease_hpo_terms"]):
                drop["too_few_hpo_terms"] += 1
                continue
            pool.append(dict(vid=c["vid"], gene=c["gene"], consequence=c["consequence"], disease=db, moi=m,
                             branch=primary(db), key=detail[c["vid"]]["key"]))
    keys = sorted({r["key"] for r in pool})
    region = in_region(keys)
    fasta = pysam.FastaFile(str(FASTA))
    ref_ok = {k for k in keys if fasta.fetch(k[0], int(k[1]) - 1, int(k[1])).upper() == k[2]}
    hit, n_samples = carried(keys, args.bcftools, out)
    eligible = []
    for r in pool:
        k = r["key"]
        if k not in region:
            drop["outside_harmonised_region"] += 1
        elif k not in ref_ok:
            drop["ref_mismatch"] += 1
        elif k in hit:
            drop["carried_by_a_background"] += 1
        else:
            eligible.append(r)
    chosen = cd.preview(eligible, cat)

    rows = []
    for r in sorted(chosen, key=lambda x: x["gene"]):
        d = detail[r["vid"]]
        model = "autosomal_dominant" if r["moi"] == "AD" else "autosomal_recessive"
        rows.append({
            "causal_variant_id": f"it3_catalogue_v2__{r['gene']}",
            "variant_key": ":".join(r["key"]), "clinvar_variation_id": r["vid"], "gene": r["gene"],
            "clinical_significance": d["sig"], "review_status": d["rev"], "disease_ids": r["disease"],
            "disease_name": names.get(r["disease"], ""), "n_disease_hpo_terms": len(terms[r["disease"]]),
            "inheritance_model": model, "spike_genotype": "0|1" if r["moi"] == "AD" else "1|1",
            "clinvar_conditions": d["cond"], "selection_rule_id": "clinvar_expansion_v2_stratified",
            "selection_reason": "sha256(VariationID) order; HPO-branch floor then fill; stratum quota",
            "case_set_id": "it3_catalogue_v2", "case_set_role": "expansion", "leakage_robust": "true",
            "absent_from_baseline": "true", "baseline_clinvar_release": "20240730",
            "background_absence_method": f"local_cache_exact_allele_{sum(n_samples.values())}_samples",
            "clinvar_release": "20260728", "hpo_release": "v2026-06-23",
            "coding_region_definition": "iteration2_harmonised_analysis_region", "genome_build": "GRCh38",
            "selected_date": str(date.today()), "selection_origin": "it3_catalogue_v2",
            "consequence": r["consequence"], "primary_hpo_branch": r["branch"],
            "primary_hpo_branch_label": labels.get(r["branch"], ""),
            "stratum": f"{r['moi']}_{r['consequence']}",
            "sha256_order_key": hashlib.sha256(r["vid"].encode()).hexdigest()[:16],
        })
    cols = list(rows[0])
    man = out / "causal_variants_it3_catalogue_v2.tsv"
    with open(man, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        with open(out / f"causal_{r['gene']}.tsv", "w", newline="") as h:
            w = csv.DictWriter(h, cols, delimiter="\t")
            w.writeheader()
            w.writerow(r)
    strata = collections.Counter(r["stratum"] for r in rows)
    br = collections.Counter(r["primary_hpo_branch_label"] for r in rows)
    pool_br = collections.Counter(r["branch"] for r in {x["disease"]: x for x in eligible}.values())
    summary = {
        "selection_rule_id": "clinvar_expansion_v2_stratified", "n_selected": len(rows),
        "target": cat["n_diseases"], "target_met": len(rows) == cat["n_diseases"],
        "strata": dict(strata), "per_stratum_target": cat["per_stratum"],
        "primary_hpo_branches_selected": dict(br), "n_branches_selected": len(br),
        "n_branches_in_eligible_pool": len(pool_br),
        "pool_rows_before_region_absence": len(pool), "eligible_rows": len(eligible),
        "eligible_genes": len({r["gene"] for r in eligible}), "eligible_diseases": len({r["disease"] for r in eligible}),
        "eligible_by_stratum_genes": {f"{m}_{c}": len({r['gene'] for r in eligible if r['moi'] == m and r['consequence'] == c})
                                      for m in ("AD", "AR") for c in ("missense", "nonsense")},
        "dropped": dict(drop), "background_cache_samples": n_samples,
        "excluded_bridge_genes": sorted(bridge_genes),
        "forbidden_inputs_read": [],
    }
    (out / "selection_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
