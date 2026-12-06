from __future__ import annotations

import pandas as pd

from pipeline.snp_priority_score import calculate_snp_priority_scores


def _evidence_tables():
    eqtl_pqtl_evidence = pd.DataFrame(
        {
            "SNP": ["rs3754446", "rs_b", "rs_c", "rs_d", "rs_e"],
            "GENE(S)": ["GSTM2, GSTM5", "GENE_B", "GENE_C", "GENE_D", "GENE_E"],
            "EQTL_SCORE": [2, 0, 0, 0, 0],
            "PQTL_SCORE": [3, 0, 0, 0, 0],
        }
    )
    skin_expression = pd.DataFrame(
        {
            "GENE": ["GSTM2", "GSTM5", "GENE_B", "GENE_C"],
            "SKIN_EXPRESSION_SCORE": [2, 2, 1, 0],
        }
    )
    literature_evidence = pd.DataFrame(
        {
            "GENE": ["GSTM2", "GSTM5", "GENE_B"],
            "LITERATURE_SCORE": [2, 2, 1],
        }
    )
    pathway_evidence = pd.DataFrame(
        {
            "GENE": ["GSTM2", "GSTM5", "GENE_B", "GENE_D"],
            "PATHWAY_SCORE": [3, 0, 1, 1],
        }
    )
    return eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence


def test_snp_priority_score_matches_reported_example():
    eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence = _evidence_tables()

    result = calculate_snp_priority_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )
    top = result[result["SNP"] == "rs3754446"].iloc[0]

    # 2*3 (max pathway: GSTM2=3, GSTM5=0) + 1.5*2 (eQTL) + 1.5*3 (pQTL)
    # + 1*2 (max skin expression) + 0.5*2 (max literature) = 16.5
    assert top["SNP_PRIORITY_SCORE"] == 16.5
    assert top["PATHWAY_SCORE"] == 3
    assert top["SKIN_EXPRESSION_SCORE"] == 2
    assert top["LITERATURE_SCORE"] == 2
    assert top["MAIN_REASON"] == "Supported by all five evidence layers"
    assert top["RANK"] == 1
    assert top["PRIORITY"] == "High"


def test_snp_priority_score_ranking_and_priority_tiers():
    eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence = _evidence_tables()

    result = calculate_snp_priority_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )

    # Scores should be sorted descending, and RANK should follow that order.
    assert list(result["SNP_PRIORITY_SCORE"]) == sorted(result["SNP_PRIORITY_SCORE"], reverse=True)
    assert list(result["RANK"]) == list(range(1, len(result) + 1))

    # 5 rows -> 2 High, 2 Medium, 1 Low (ceil(5*0.4)=2, ceil(5*0.35)=2).
    assert list(result["PRIORITY"]) == ["High", "High", "Medium", "Medium", "Low"]

    # rs_e has no evidence in any layer.
    bottom = result[result["SNP"] == "rs_e"].iloc[0]
    assert bottom["SNP_PRIORITY_SCORE"] == 0
    assert bottom["MAIN_REASON"] == "No supporting evidence found"


def test_snp_priority_score_preserves_domain_columns():
    tables = list(_evidence_tables())
    tables[0]["DOMAIN_TAGS"] = "oxidative_stress; inflammation"
    tables[0]["PRIMARY_DOMAIN"] = "oxidative_stress"

    result = calculate_snp_priority_scores(*tables)

    assert set(result["DOMAIN_TAGS"]) == {"oxidative_stress; inflammation"}
    assert set(result["PRIMARY_DOMAIN"]) == {"oxidative_stress"}


def test_snp_priority_score_uses_only_primary_domain_pathway_evidence():
    qtl, skin, literature, _ = _evidence_tables()
    qtl = qtl.iloc[:2].copy()
    qtl.iloc[1, qtl.columns.get_loc("GENE(S)")] = "GSTM2, GSTM5"
    qtl["PRIMARY_DOMAIN"] = ["oxidative_stress", "inflammation"]
    qtl["DOMAIN_TAGS"] = "oxidative_stress; inflammation"
    pathways = pd.DataFrame({
        "GENE": ["GSTM2", "GSTM2", "GSTM5"],
        "PRIMARY_DOMAIN": ["oxidative_stress", "inflammation", "inflammation"],
        "PATHWAY_SCORE": [3, 0, 2],
    })
    result = calculate_snp_priority_scores(qtl, skin, literature, pathways).set_index("SNP")
    assert result.loc["rs3754446", "PATHWAY_SCORE"] == 3
    assert result.loc["rs_b", "PATHWAY_SCORE"] == 2
    assert result.loc["rs_b", "SNP_PRIORITY_SCORE"] == 7


def test_preservation_missing_evidence_and_determinism():
    from pandas.testing import assert_frame_equal

    tables = list(_evidence_tables())
    tables[0]["GWAS_P_VALUE"] = "1e-12"
    tables[0]["CUSTOM_ANNOTATION"] = range(5)
    tables[0].loc[0, "EQTL_SCORE"] = float("nan")
    source = tables[0].copy()
    result = calculate_snp_priority_scores(*tables)
    assert len(result) == len(source) == result.SNP.nunique()
    assert_frame_equal(result[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert result.set_index("SNP").loc["rs3754446", "SNP_PRIORITY_SCORE"] == 13.5
    shuffled = [table.sample(frac=1, random_state=17) for table in tables]
    assert_frame_equal(result, calculate_snp_priority_scores(*shuffled))


def test_duplicate_snps_rejected_and_empty_preserved():
    import pytest

    tables = list(_evidence_tables())
    empty = calculate_snp_priority_scores(tables[0].iloc[:0], *tables[1:])
    assert empty.empty
    assert set(tables[0].columns) <= set(empty.columns)
    tables[0] = pd.concat([tables[0], tables[0].iloc[:1]])
    with pytest.raises(ValueError, match="unique"):
        calculate_snp_priority_scores(*tables)


def test_duplicate_gene_rows_use_maximum():
    tables = list(_evidence_tables())
    tables[1] = pd.concat([tables[1], pd.DataFrame({"GENE": ["GSTM2"], "SKIN_EXPRESSION_SCORE": [0]})])
    result = calculate_snp_priority_scores(*tables)
    assert result.set_index("SNP").loc["rs3754446", "SKIN_EXPRESSION_SCORE"] == 2
