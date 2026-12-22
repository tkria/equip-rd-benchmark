"""Per-run results of every ranking arm as one long table, and backgrounds x diseases hit matrices.

Exomiser and LIRICAL aggregates (`<wp>/results`, `<wp>/lirical_results`) carry only a run hash; the
condition comes from `<wp>/runs.tsv`. DeepRare results are per case (`scored.tsv`). Every loader returns
one row per (gene, background) and condition with a `hit_<k>` column per k:

    hit = 1 if the causal gene (variant, disease) is at rank <= k
          0 if it is ranked lower, not found, or the causal allele was filtered out (a miss)
          NaN if the tool was not run on that case (never counted as a miss)
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from equip_rd.config import ROOT

IT3 = ROOT / "data/interim/it3"
DEEPRARE = {"core": IT3 / "deeprare_geno/scored.tsv", "hgdp": IT3 / "deeprare_geno_hgdp/scored.tsv",
            "phenotype_only": IT3 / "deeprare_biolord/scored.tsv",
            # iteration 5: the second catalogue on the same backgrounds (iteration5.deeprare_v3)
            "core_v3": ROOT / "data/interim/it5/deeprare_v3_core/scored_sonnet.tsv",
            "hgdp_v3": ROOT / "data/interim/it5/deeprare_v3_hgdp/scored_sonnet.tsv",
            # first catalogue re-scored with the iteration-5 judge (claude-sonnet-5-5)
            "core_sonnet": IT3 / "deeprare_geno/scored_sonnet.tsv", "hgdp_sonnet": IT3 / "deeprare_geno_hgdp/scored_sonnet.tsv"}
KS = (1, 5, 10)


def _parts(d: Path) -> pd.DataFrame:
    parts = sorted(d.glob("part-*.parquet"))
    if not parts:
        return pd.DataFrame()
    return pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True).drop_duplicates("run_hash")


def runs(wp: str | Path) -> pd.DataFrame:
    """runs.tsv of a work package (one row per gene x background x condition)."""
    wp = IT3 / wp if isinstance(wp, str) else wp
    r = pd.read_csv(wp / "runs.tsv", sep="\t", dtype={"run_hash": str, "lso": str, "threshold": str})
    r["causal_retained"] = r.causal_retained.astype(int)
    return r


def _hits(rank: pd.Series, ran: pd.Series, retained: pd.Series, ks=KS) -> dict[str, pd.Series]:
    rank = pd.to_numeric(rank, errors="coerce")
    out = {}
    for k in ks:
        h = ((rank <= k) & rank.notna()).astype(float)
        h[retained == 0] = 0.0
        h[~ran & (retained == 1)] = np.nan
        out[f"hit_{k}"] = h
    return out


def exomiser(wp: str | Path, metric: str = "gene") -> pd.DataFrame:
    """Exomiser hits; metric 'gene' (gene_rank), 'variant' (conservative variant rank) or
    'phenotype_only' (rank of the causal gene by its hiPhive phenotype score alone)."""
    col = {"gene": "gene_rank", "variant": "variant_rank_worst", "phenotype_only": "pheno_rank_gene"}[metric]
    wp = IT3 / wp if isinstance(wp, str) else wp
    r = runs(wp)
    res = _parts(wp / "results")
    if res.empty:
        raise FileNotFoundError(f"no Exomiser results in {wp}")
    d = r.merge(res[["run_hash", col, "n_variants_ranked"]], on="run_hash", how="left")
    ran = d.run_hash.isin(res.run_hash)
    d = d.assign(**_hits(d[col], ran, d.causal_retained), tool="Exomiser", metric=metric)
    return d


def lirical(wp: str | Path) -> pd.DataFrame:
    """LIRICAL genome-aware hits (gene level); cases LIRICAL was not run on are NaN."""
    wp = IT3 / wp if isinstance(wp, str) else wp
    r = runs(wp)
    res = _parts(wp / "lirical_results")
    if res.empty:
        raise FileNotFoundError(f"no LIRICAL results in {wp}")
    d = r.merge(res[["run_hash", "gene_rank_lirical"]], on="run_hash", how="left")
    ran = d.run_hash.isin(res.run_hash)
    return d.assign(**_hits(d.gene_rank_lirical, ran, d.causal_retained), tool="LIRICAL", metric="gene")


def deeprare(arm: str, level: str = "strict") -> pd.DataFrame:
    """DeepRare hits for one arm ('core', 'hgdp'); level 'strict' or 'lenient'. Five answers, so k <= 5."""
    d = pd.read_csv(DEEPRARE[arm], sep="\t", dtype=str, keep_default_na=False)
    col = "rank_of_true" if level == "strict" else "rank_of_true_lenient"
    rank = pd.to_numeric(d[col], errors="coerce")
    out = d[["gene", "population", "background_id", "sample_id"]].copy()
    # an empty answer (parse_route 'empty': API timeout, iteration-5 decision 2026-12-02) is missing, never a miss
    empty = d["parse_route"].eq("empty") if "parse_route" in d else pd.Series(False, index=d.index)
    for k in (1, 5):
        out[f"hit_{k}"] = ((rank <= k) & rank.notna()).astype(float).where(~empty)
    out["tool"], out["metric"] = "DeepRare", f"disease_{level}"
    out["rule"], out["lso"] = "grpmax", "1" if arm.startswith("core") else "0"
    return out


def hit_matrix(d: pd.DataFrame, k: int, genes: list[str], backgrounds: list[str] | None = None) -> np.ndarray:
    """Backgrounds x diseases matrix of hit_<k> (NaN where not run), columns in the order of `genes`."""
    piv = d.pivot_table(index="background_id", columns="gene", values=f"hit_{k}", aggfunc="first", dropna=False)
    piv = piv.reindex(columns=genes)
    if backgrounds is not None:
        piv = piv.reindex(index=backgrounds)
    piv = piv.dropna(how="all")
    return piv.to_numpy(float)
