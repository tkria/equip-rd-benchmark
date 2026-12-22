#!/usr/bin/env python3
"""Rank the causal variant among each case's candidates by a variant effect predictor's score alone.

Input: a TSV of scores keyed by variant (columns variant_key = chrom:pos:ref:alt on GRCh38, and one score column;
higher = more damaging; leave a variant out, or its score empty, if your predictor does not score it).
Output: gene, genome_id, rank -- ready for scripts/score.py with the same --rule and --threshold.

The rank is conservative, as in the paper: 1 + the number of the genome's candidates scoring at least as high as the
causal variant (ties count against it); unscored candidates never count. A disease whose causal variant is not scored
is left out (not a miss), so recall is over the diseases the predictor scores. Candidates are the genome's carried SNVs
that the frequency rule keeps (default: group-maximum, 1%, leave-self-out for 1000 Genomes).

    uv run python scripts/rank_by_score.py --scores data/predictors/alphamissense.tsv --column AlphaMissense \
        --out work/alphamissense_ranks.tsv
    uv run python scripts/score.py --results work/alphamissense_ranks.tsv --name AlphaMissense --out results/alphamissense
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from equip_rd import kit  # noqa: E402
from equip_rd.it3_filter import is_candidate  # noqa: E402


def ranks(scores: pd.Series, cohort: str, rule: str, threshold: float, lso: bool) -> pd.DataFrame:
    """scores: indexed by variant_key. Returns gene, genome_id, rank (NaN rows dropped: causal not scored)."""
    scores = scores[~scores.index.duplicated()].astype(float)
    dis = kit.diseases()
    causal = scores.reindex(dis.variant_key).to_numpy(float)
    g = kit.genomes()
    g = g[g.cohort == cohort]
    t = kit.frequency_rows(cohort, rule, lso, list(g.genome_id))
    t = t[is_candidate(t.action.to_numpy(), t.af.to_numpy(float), threshold)]
    key = t.chrom + ":" + t.pos.astype(str) + ":" + t.ref + ":" + t.alt
    t = t.assign(score=scores.reindex(key).to_numpy(float))
    idx = t.groupby("background_id").indices
    vals = t.score.to_numpy(float)
    ok = ~np.isnan(causal)
    rows = []
    for gid in g.genome_id:
        v = vals[idx[gid]] if gid in idx else np.array([])
        v = np.sort(v[~np.isnan(v)])
        r = np.full(len(causal), np.nan)
        r[ok] = 1 + (len(v) - np.searchsorted(v, causal[ok], side="left"))
        rows.append(pd.DataFrame({"gene": dis.gene.to_numpy(), "genome_id": gid, "rank": r}))
    out = pd.concat(rows, ignore_index=True).dropna(subset=["rank"])
    out["rank"] = out["rank"].astype(int)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--scores", required=True)
    ap.add_argument("--column", default=None, help="score column (default: the only column besides variant_key)")
    ap.add_argument("--cohort", choices=("1000G", "HGDP"), default="1000G")
    ap.add_argument("--rule", choices=("grpmax", "global", "faf95"), default="grpmax")
    ap.add_argument("--threshold", type=float, default=0.01)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    s = pd.read_csv(a.scores, sep="\t", dtype={"variant_key": str})
    col = a.column or next(c for c in s.columns if c != "variant_key")
    s = pd.to_numeric(s.set_index("variant_key")[col], errors="coerce")
    r = ranks(s, a.cohort, a.rule, a.threshold, kit.leave_self_out(a.cohort))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    r.to_csv(a.out, sep="\t", index=False)
    print(f"{len(r)} ranks over {r.gene.nunique()} diseases with a scored causal variant -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
