#!/usr/bin/env python3
"""Write the realised sampled phenotype profile of every disease in a catalogue (frozen before any run).

Uses exactly the construction of scripts/it3/make_runs.py (iteration3.phenotype_profiles.sampled; seed key
case_set_id + "__" + gene), so the profiles the runs will use are the ones committed here.

    uv run python scripts/it4/freeze_profiles.py --catalogue data/manifests/it4/catalogue_v3/causal_variants_it4_catalogue_v3.tsv
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.cases import build_profile, load_hpo_ontology  # noqa: E402
from equip_rd.config import iteration3  # noqa: E402

HPO = ROOT / "data/raw/ontologies/hp_v2026-06-23.json"
HPOA = ROOT / "data/raw/ontologies/phenotype_v2026-06-23.hpoa"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalogue", required=True)
    a = ap.parse_args()
    sampled = iteration3()["phenotype_profiles"]["sampled"]
    onto = load_hpo_ontology(HPO)
    hpoa_rows = [dict(zip(["database_id", "disease_name", "qualifier", "hpo_id", "reference", "evidence", "onset", "frequency",
                           "sex", "modifier", "aspect", "biocuration"], l.rstrip("\n").split("\t")))
                 for l in open(HPOA) if not l.startswith("#") and not l.startswith("database_id")]
    pcfg = {"profile_id": "p", "source": "hpoa", "aspect": "P", "exclude_negated": True, "exclude_inheritance_terms": True,
            "order": "sorted_by_hpo_id", "construction": "sampled_scrambled_v1", "n_terms": sampled["n_terms"],
            "scramble_factor": sampled["scramble_factor"], "base_seed": sampled["base_seed"]}
    cat = Path(a.catalogue)
    rows = []
    for r in csv.DictReader(open(cat), delimiter="\t"):
        disease = r["disease_ids"].split(";")[0]
        prof = build_profile(hpoa_rows, disease, pcfg, ontology=onto, seed_key=r["case_set_id"] + "__" + r["gene"])
        rows.append(dict(gene=r["gene"], disease_id=disease, case_set_id=r["case_set_id"], n_terms=len(prof.terms),
                         hpo_terms=";".join(prof.terms)))
    out = cat.parent / "phenotype_profiles_sampled.tsv"
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} profiles -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
