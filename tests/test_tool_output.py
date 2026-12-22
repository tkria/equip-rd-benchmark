from equip_rd.tool_output import entrez_ids, exomiser_ranks, lirical_gene_rank

EXOMISER = """#RANK\tID\tGENE_SYMBOL\tCONTIG\tSTART\tEND\tREF\tALT\tEXOMISER_GENE_COMBINED_SCORE
1\ta\tG1\t1\t100\t100\tA\tG\t0.9
1\tb\tG1\t1\t150\t150\tC\tT\t0.9
2\tc\tG2\t2\t200\t200\tG\tA\t0.5
2\td\tG2\t2\t210\t210\tT\tC\t0.5
3\te\tG3\t3\t300\t300\tA\tC\t0.1
"""

LIRICAL = """! LIRICAL TSV
rank\tdiseaseName\tdiseaseCurie\tpretestprob\tposttestprob\tcompositeLR\tentrezGeneId\tvariants
1\tD1\tOMIM:1\t0.1\t0.9\t10\tNCBIGene:11\t-
2\tD2\tOMIM:2\t0.1\t0.5\t5\tNCBIGene:22\t-
3\tD3\tOMIM:3\t0.1\t0.4\t4\tNCBIGene:22\t-
"""


def test_exomiser_ranks(tmp_path):
    f = tmp_path / "x.variants.tsv"
    f.write_text(EXOMISER)
    # gene rank is Exomiser's own (dense) rank; the variant rank is the worst place among the tied rows
    assert exomiser_ranks(f, "chr2:200:G:A") == (2, 4, 5)
    assert exomiser_ranks(f, "chr1:150:C:T") == (1, 2, 5)
    assert exomiser_ranks(f, "chr3:300:A:C") == (3, 5, 5)
    # matched on the variant, never on the gene: another allele at the same site is not the causal variant
    assert exomiser_ranks(f, "chr2:200:G:T") == (None, None, 5)


def test_lirical_gene_rank(tmp_path):
    f = tmp_path / "lirical.tsv"
    f.write_text(LIRICAL)
    assert lirical_gene_rank(f, "NCBIGene:22") == (2, 3)      # the first disease linked to the gene
    assert lirical_gene_rank(f, "NCBIGene:99") == (None, 3)


def test_entrez_ids(tmp_path):
    f = tmp_path / "hgnc_complete_set.txt"
    f.write_text("hgnc_id\tsymbol\tentrez_id\nHGNC:1\tFBN1\t2200\nHGNC:2\tX\t\n")
    assert entrez_ids(f) == {"FBN1": "NCBIGene:2200"}
