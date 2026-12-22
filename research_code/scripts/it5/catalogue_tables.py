#!/usr/bin/env python3
"""Iteration 5 (A7): the 300-disease set against the eligible pool, by primary HPO organ system and by stratum.

Eligible pool: the frozen catalogue-v2 eligible pool (source_data/catalogue_pool_branches.tsv, catalogue_pool_strata.tsv); the
second catalogue was drawn from the same pool after removing the first catalogue's genes and diseases, so the 300 selected
diseases are a subset of it. Selected: data/manifests/it4/catalogue_union_v2_v3.tsv.

    uv run python scripts/it5/catalogue_tables.py --out results/source_data
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from equip_rd.figures import contracts  # noqa: E402

UNION = ROOT / "data/manifests/it4/catalogue_union_v2_v3.tsv"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(ROOT / "results/source_data"))
    ap.add_argument("--pool", default=str(ROOT / "source_data"), help="directory with the frozen catalogue_pool_* tables")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cat = pd.read_csv(UNION, sep="\t", dtype=str)
    assert len(cat) == 300 and cat.causal_variant_id.is_unique
    pool_b = pd.read_csv(Path(a.pool) / "catalogue_pool_branches.tsv", sep="\t", dtype={"hpo_branch_id": str})
    sel_b = cat.groupby("primary_hpo_branch").size()
    missing = sorted(set(sel_b.index) - set(pool_b.hpo_branch_id))
    if missing:
        raise SystemExit(f"selected branches absent from the pool table: {missing}")
    br = pool_b[["hpo_branch_id", "hpo_branch_label"]].copy()
    br["n_eligible"] = pool_b.n_diseases_primary.astype(int)
    br["n_selected"] = br.hpo_branch_id.map(sel_b).fillna(0).astype(int)
    assert br.n_selected.sum() == 300 and (br.n_selected <= br.n_eligible).all()
    br = br.sort_values(["n_eligible", "hpo_branch_label"], ascending=[False, True])
    pool_s = pd.read_csv(Path(a.pool) / "catalogue_pool_strata.tsv", sep="\t")
    inh = cat.inheritance_model.map({"autosomal_dominant": "AD", "autosomal_recessive": "AR"})
    if inh.isna().any():
        raise SystemExit(f"unexpected inheritance values {sorted(set(cat.inheritance_model[inh.isna()]))}")
    sel_s = pd.DataFrame({"inheritance": inh, "consequence": cat.consequence}).value_counts()
    st = pool_s[["inheritance", "consequence"]].copy()
    st["n_eligible_genes"] = pool_s.n_genes_pool.astype(int)
    st["n_selected"] = [int(sel_s.get((i, c), 0)) for i, c in zip(st.inheritance, st.consequence)]
    assert st.n_selected.sum() == 300
    for name, df in (("it5_catalogue_branches", br), ("it5_catalogue_strata", st)):
        errs = contracts.validate(name, df)
        if errs:
            raise SystemExit("\n".join(errs))
        df.to_csv(out / f"{name}.tsv", sep="\t", index=False)
        print(f"{name}: {len(df)} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
