#!/usr/bin/env python3
"""Select and freeze disease catalogue v3 (configs/poc.yaml iteration4.catalogue_v3).

Eligibility is that of catalogue v2 (scripts/it3/select_catalogue_v2.py), rebuilt with the same code
(`scripts/it3/catalogue_v2_tables.eligible_pool`), which first must reproduce the frozen v2 pool. Then:
  * genes and diseases of catalogue v2 are removed (the bridge set and RUNX1 already are);
  * the exact allele must not be carried by any genome of an additional HGDP group (not in this release; the iteration-4 group added to the
    260 iteration-3 backgrounds), checked in the HGDP statphase file.
Selection: the v2 rule (cd.preview: sha256(VariationID) order, branch floor, one gene per disease and one
disease per gene) with the largest equal per-stratum quota q <= per_stratum_max that fills all four strata.
No outcome of any kind is read.

Writes data/manifests/it4/catalogue_v3/ (causal manifest, per-gene manifests, selection summary).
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
import tempfile
from datetime import date
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.config import iteration3, iteration4  # noqa: E402

spec = importlib.util.spec_from_file_location("v2t", ROOT / "scripts/it3/catalogue_v2_tables.py")
v2t = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v2t)
cd, sel_mod = v2t.cd, v2t.sel_mod
V2 = ROOT / "data/manifests/it3/catalogue_v2"
OUT = ROOT / "data/manifests/it4/catalogue_v3"
STATPHASE = ROOT / "data/interim/oceanian_out_of_reference_v1/statphase_probe/hgdp_wgs.20190516.statphase.autosomes.vcf.gz"
SNAPSHOT = ROOT / "data/manifests/oceanian_v1/hgdp_wgs.20190516.metadata.snapshot.txt"


def carried_by(samples: list[str], keys: list[tuple], bcftools: str) -> set[tuple]:
    with tempfile.TemporaryDirectory() as tmp:
        s, r = Path(tmp) / "s.txt", Path(tmp) / "r.tsv"
        s.write_text("\n".join(samples) + "\n")
        r.write_text("".join(f"{c}\t{p}\n" for c, p in sorted({(k[0], int(k[1])) for k in keys})))
        q = subprocess.run([bcftools, "query", "-S", str(s), "-R", str(r), "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",
                            str(STATPHASE)], capture_output=True, text=True, check=True).stdout
    want, hit = set(keys), set()
    for line in q.splitlines():
        c, p, ref, alt, *gts = line.split("\t")
        for i, a in enumerate(alt.split(","), start=1):
            k = (c, p, ref, a)
            if k in want and any(str(i) in g.replace("|", "/").split("/") for g in gts):
                hit.add(k)
    return hit


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bcftools", default=str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))
    a = ap.parse_args()
    cfg3, cfg4 = iteration3(), iteration4()
    c3 = cfg4["catalogue_v3"]
    frozen = json.loads((V2 / "selection_summary.json").read_text())
    v2 = pd.read_csv(V2 / "causal_variants_it3_catalogue_v2.tsv", sep="\t", dtype=str)

    eligible, labels = v2t.eligible_pool(a.bcftools)
    for k, v in dict(eligible_rows=len(eligible), eligible_genes=len({r["gene"] for r in eligible}),
                     eligible_diseases=len({r["disease"] for r in eligible})).items():
        if v != frozen[k]:
            raise SystemExit(f"eligible pool differs from the frozen v2 summary: {k} {v} != {frozen[k]}")
    if sorted(r["gene"] for r in cd.preview(eligible, cfg3["catalogue"])) != sorted(v2.gene):
        raise SystemExit("the v2 rule no longer reproduces the frozen v2 genes")

    drop = collections.Counter()
    v2_genes, v2_diseases = set(v2.gene), set(v2.disease_ids)
    pool = []
    for r in eligible:
        if r["gene"] in v2_genes:
            drop["catalogue_v2_gene"] += 1
        elif r["disease"] in v2_diseases:
            drop["catalogue_v2_disease"] += 1
        else:
            pool.append(r)
    snap = pd.read_csv(SNAPSHOT, sep="\t", dtype=str)
    added = {code: sorted(snap[snap.population.isin(s["hgdp_populations"])]["sample"].unique())
             for code, s in cfg4["out_of_reference_groups_added"].items()}
    hit = carried_by([s for v in added.values() for s in v], sorted({r["key"] for r in pool}), a.bcftools)
    drop["carried_by_an_added_background"] = sum(1 for r in pool if r["key"] in hit)
    pool = [r for r in pool if r["key"] not in hit]

    chosen, q = [], 0
    for quota in range(int(c3["per_stratum_max"]), 0, -1):
        cat = dict(strata=c3["strata"], per_stratum=quota, n_diseases=4 * quota,
                   min_per_primary_hpo_branch=c3["min_per_primary_hpo_branch"])
        pick = cd.preview(pool, cat)
        fill = collections.Counter((r["moi"], r["consequence"]) for r in pick)
        if len(fill) == 4 and all(v == quota for v in fill.values()):
            chosen, q = pick, quota
            break
    if not chosen:
        raise SystemExit("no balanced v3 selection is possible")

    OUT.mkdir(parents=True, exist_ok=True)
    tmpl = v2.iloc[0].to_dict()          # constant fields (releases, region, build, leakage flags) as in v2
    rows = []
    import gzip
    detail = {}
    want_ids = {r["vid"] for r in chosen}
    with gzip.open(sel_mod.DATA / "raw/clinvar/clinvar_20260728.vcf.gz", "rt") as h:
        for line in h:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] in want_ids:
                d = cd.info(f[7])
                detail[f[2]] = dict(sig=d.get("CLNSIG"), rev=d.get("CLNREVSTAT"), cond=d.get("CLNDN", ""))
    terms, _inh = cd.annotations(sel_mod.DATA / "raw/ontologies/phenotype_v2026-06-23.hpoa")
    names = {}
    for line in open(sel_mod.DATA / "raw/ontologies/phenotype_v2026-06-23.hpoa"):
        if not line.startswith("#") and not line.startswith("database_id"):
            f = line.split("\t")
            names.setdefault(f[0], f[1])
    n_bg = sum(frozen["background_cache_samples"].values()) + sum(len(v) for v in added.values())
    for r in sorted(chosen, key=lambda x: x["gene"]):
        d = detail[r["vid"]]
        row = dict(tmpl)
        row.update({
            "causal_variant_id": f"it4_catalogue_v3__{r['gene']}", "variant_key": ":".join(r["key"]),
            "clinvar_variation_id": r["vid"], "gene": r["gene"], "clinical_significance": d["sig"],
            "review_status": d["rev"], "disease_ids": r["disease"], "disease_name": names.get(r["disease"], ""),
            "n_disease_hpo_terms": len(terms[r["disease"]]),
            "inheritance_model": "autosomal_dominant" if r["moi"] == "AD" else "autosomal_recessive",
            "spike_genotype": "0|1" if r["moi"] == "AD" else "1|1", "clinvar_conditions": d["cond"],
            "selection_rule_id": "clinvar_expansion_v3_stratified",
            "selection_reason": "v2 rule on the v2-disjoint pool; largest balanced quota <= per_stratum_max",
            "case_set_id": "it4_catalogue_v3", "case_set_role": "expansion",
            "background_absence_method": f"local_cache_exact_allele_{n_bg}_samples",
            "selected_date": str(date.today()), "selection_origin": "it4_catalogue_v3",
            "consequence": r["consequence"], "primary_hpo_branch": r["branch"],
            "primary_hpo_branch_label": labels.get(r["branch"], ""), "stratum": f"{r['moi']}_{r['consequence']}",
            "sha256_order_key": hashlib.sha256(r["vid"].encode()).hexdigest()[:16],
        })
        rows.append(row)
    cols = list(rows[0])
    with open(OUT / "causal_variants_it4_catalogue_v3.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
    for row in rows:
        with open(OUT / f"causal_{row['gene']}.tsv", "w", newline="") as h:
            w = csv.DictWriter(h, cols, delimiter="\t"); w.writeheader(); w.writerow(row)
    summary = {
        "selection_rule_id": "clinvar_expansion_v3_stratified", "per_stratum": q, "n_selected": len(rows),
        "strata": dict(collections.Counter(r["stratum"] for r in rows)),
        "primary_hpo_branches_selected": dict(collections.Counter(r["primary_hpo_branch_label"] for r in rows)),
        "v2_pool_reproduced": True, "pool_after_v2_exclusion_rows": len(pool) + drop["carried_by_an_added_background"],
        "eligible_rows": len(pool), "eligible_genes": len({r["gene"] for r in pool}),
        "eligible_by_stratum_genes": {f"{m}_{c}": len({r["gene"] for r in pool if r["moi"] == m and r["consequence"] == c})
                                      for m in ("AD", "AR") for c in ("missense", "nonsense")},
        "dropped": dict(drop), "added_background_samples": added, "absence_checked_samples": n_bg,
        "forbidden_inputs_read": [],
    }
    (OUT / "selection_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in ("per_stratum", "n_selected", "strata", "eligible_by_stratum_genes", "dropped")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
