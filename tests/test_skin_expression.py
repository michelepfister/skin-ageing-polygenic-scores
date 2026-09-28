from __future__ import annotations

import pandas as pd

from pipeline.skin_expression import categorize_expression, score_skin_expression


def test_categorize_expression_bins():
    assert categorize_expression(0.8) == ("Very low/not detected", 0)
    assert categorize_expression(4.1) == ("Low", 1)
    assert categorize_expression(28.6) == ("Moderate", 2)
    assert categorize_expression(997.5) == ("High", 3)


def test_score_skin_expression_filters_to_skin_tissue_and_genes_of_interest(rna_tissue_sample):
    filtered_snps = pd.DataFrame(
        {
            "SNP": ["rs1", "rs2"],
            "GENE(S)": ["GSTP1", "GSTM2, GSTM1"],
        }
    )

    result = score_skin_expression(filtered_snps, rna_tissue_file=rna_tissue_sample)

    genes = set(result["GENE"])
    assert genes == {"GSTP1", "GSTM2", "GSTM1"}
    # TCF7L2 is not in GENE(S) of any filtered SNP, so it must be excluded
    # even though it has a skin expression row in the fixture file.
    assert "TCF7L2" not in genes

    gstp1_row = result[result["GENE"] == "GSTP1"].iloc[0]
    assert gstp1_row["EXPRESSION_CATEGORY"] == "High"
    assert gstp1_row["SKIN_EXPRESSION_SCORE"] == 3


def test_score_skin_expression_skips_genes_without_skin_data(rna_tissue_sample):
    filtered_snps = pd.DataFrame({"SNP": ["rs1"], "GENE(S)": ["GSTP1, NOT_A_REAL_GENE"]})

    result = score_skin_expression(filtered_snps, rna_tissue_file=rna_tissue_sample)

    assert "NOT_A_REAL_GENE" not in set(result["GENE"])
