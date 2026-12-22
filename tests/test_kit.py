import hashlib

import numpy as np
import pandas as pd
import pytest

from equip_rd import kit, names


# -- outcomes ----------------------------------------------------------------------------------------------------
def test_hits_semantics():
    rank = pd.Series([1, 3, 7, 12, np.nan, 2, np.nan, 0])
    ranked = pd.Series([True, True, True, True, True, True, False, True])
    retained = pd.Series([1, 1, 1, 1, 1, 0, 1, 1])
    h = kit.hits(rank, ranked, retained)
    assert h.hit_1.tolist()[:6] == [1, 0, 0, 0, 0, 0]
    assert h.hit_5.tolist()[:6] == [1, 1, 0, 0, 0, 0]
    assert h.hit_10.tolist()[:6] == [1, 1, 1, 0, 0, 0]
    # causal filtered by the frequency rule: a miss even when the method returned a rank
    assert h.loc[5].tolist() == [0, 0, 0]
    # not run on a case whose causal allele was kept: missing, never a miss
    assert h.loc[6].isna().all()
    # a rank of 0 is not a valid rank: a miss
    assert h.loc[7].tolist() == [0, 0, 0]


def test_hit_matrix_shape():
    d = pd.DataFrame({"genome_id": ["a", "a", "b"], "gene": ["G1", "G2", "G1"], "hit_1": [1.0, 0.0, np.nan]})
    m = kit.hit_matrix(d, 1, ["G1", "G2"])
    assert m.shape == (1, 2)                 # genome b has no run at all: dropped
    assert m.tolist() == [[1.0, 0.0]]


# -- cases -------------------------------------------------------------------------------------------------------
def test_run_hash_definition():
    keep = {("chr2", 10, "A", "G"), ("chr1", 5, "C", "T")}
    body = "chr1:5:C:T\nchr2:10:A:G"
    expect = hashlib.sha256(("GENE|S1|True|fp\n" + body).encode()).hexdigest()[:20]
    assert kit.run_hash("GENE", "S1", True, "fp", keep) == expect


def test_profile_fingerprints():
    p = kit.profiles()
    assert len(p) == 300
    for gene, row in p.head(20).iterrows():
        assert row.fingerprint == hashlib.sha256(row.hpo_terms.replace(";", ",").encode()).hexdigest()[:16], gene


@pytest.mark.parametrize("rule", ["grpmax", "global", "faf95"])
def test_cases_match_paper(rule):
    """A few rebuilt 1000 Genomes cases have the paper's case identifiers (make verify checks all of them)."""
    genes = list(kit.diseases().gene[:5])
    gids = list(kit.genomes().query("cohort == '1000G'").genome_id[::40])
    built = kit.build("1000G", rule, 0.01, True, None, genes, gids, progress=None)
    b = kit.baselines("exomiser")
    b = b[(b.rule == rule) & (b.threshold == "0.01") & b.gene.isin(genes) & b.genome_id.isin(gids)]
    m = built.merge(b, on=["gene", "genome_id"], suffixes=("", "_paper"))
    assert len(m) == len(genes) * len(gids)
    assert (m.case_id == m.run_hash).all()
    assert (m.causal_retained == m.causal_retained_paper).all()


def test_tables_consistent():
    d, g = kit.diseases(), kit.genomes()
    assert len(d) == 300 and d.gene.is_unique
    assert len(g) == 260 and g.genome_id.is_unique
    assert (g.cohort == "1000G").sum() == 120 and (g.cohort == "HGDP").sum() == 140
    assert set(kit.profiles().index) == set(d.gene)


# -- release -----------------------------------------------------------------------------------------------------
def test_source_data_names():
    shipped = {p.stem for p in (kit.DATA / "source_data").glob("*.tsv")}
    assert set(names.SOURCE_DATA) <= shipped
    extra = shipped - set(names.SOURCE_DATA)
    assert extra == {"table_s1_diseases", "table_s2_comparisons"}
    assert len(names.ORIGINAL) == len(names.SOURCE_DATA)


def test_checksums():
    sums = (kit.DATA / "SHA256SUMS").read_text().split("\n")
    entries = [line.split("  ", 1) for line in sums if line]
    assert entries
    for digest, rel in entries:
        assert hashlib.sha256((kit.DATA / rel).read_bytes()).hexdigest() == digest, rel
