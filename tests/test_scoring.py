import numpy as np
import pandas as pd

from equip_rd import kit


def test_holm(score_mod):
    adj = score_mod.holm(np.array([0.01, 0.04, 0.03]))
    assert np.allclose(adj, [0.03, 0.06, 0.06])


def test_verdict(score_mod):
    m = 0.10
    assert score_mod.verdict(-0.05, 0.05, m) == "equivalent"
    assert score_mod.verdict(-0.30, -0.12, m) == "lower"
    assert score_mod.verdict(0.12, 0.30, m) == "higher"
    assert score_mod.verdict(-0.20, 0.05, m) == "not_resolved"


def _exomiser_results(tmp_path, by):
    b = kit.baselines("exomiser")
    b = b[(b.rule == "grpmax") & (b.threshold == "0.01") & (b.causal_retained == 1)]
    b = b.assign(rank=b.gene_rank.astype("Int64").astype(str).replace("<NA>", ""))
    p = tmp_path / f"results_{by}.tsv"
    cols = ["case_id", "rank"] if by == "case_id" else ["gene", "genome_id", "rank"]
    b.rename(columns={"run_hash": "case_id"})[cols].to_csv(p, sep="\t", index=False)
    return p


def test_result_formats_agree(score_mod, tmp_path):
    a = score_mod.load_results(_exomiser_results(tmp_path, "case_id"), "grpmax", "0.01", None)
    b = score_mod.load_results(_exomiser_results(tmp_path, "gene"), "grpmax", "0.01", None)
    key = ["gene", "genome_id"]
    a, b = a.sort_values(key).reset_index(drop=True), b.sort_values(key).reset_index(drop=True)
    pd.testing.assert_frame_equal(a[key + ["hit_1", "hit_5", "hit_10"]], b[key + ["hit_1", "hit_5", "hit_10"]])
    ref = score_mod.baseline_hits("exomiser", "grpmax", "0.01").sort_values(key).reset_index(drop=True)
    assert np.allclose(a.hit_1.to_numpy(float), ref.hit_1.to_numpy(float), equal_nan=True)


def test_rank_by_score_ties(rank_mod, monkeypatch):
    dis = pd.DataFrame({"gene": ["G1", "G2"], "variant_key": ["chr1:100:A:G", "chr1:200:C:T"]})
    gen = pd.DataFrame({"genome_id": ["g1"], "cohort": ["1000G"]})
    rows = pd.DataFrame({"background_id": ["g1"] * 4, "chrom": ["chr1"] * 4, "pos": [1, 2, 3, 4],
                         "ref": ["A"] * 4, "alt": ["G"] * 4, "action": ["retain_as_candidate"] * 4,
                         "af": [np.nan] * 4})
    monkeypatch.setattr(rank_mod.kit, "diseases", lambda: dis)
    monkeypatch.setattr(rank_mod.kit, "genomes", lambda: gen)
    monkeypatch.setattr(rank_mod.kit, "frequency_rows", lambda *a, **k: rows)
    scores = pd.Series({"chr1:1:A:G": 0.9, "chr1:2:A:G": 0.5, "chr1:3:A:G": np.nan,
                        "chr1:100:A:G": 0.5})          # G2's causal variant has no score; chr1:4 unscored
    r = rank_mod.ranks(scores, "1000G", "grpmax", 0.01, True)
    # ties count against the causal variant; unscored candidates never do; unscored causal variants are left out
    assert r.to_dict("records") == [{"gene": "G1", "genome_id": "g1", "rank": 3}]
