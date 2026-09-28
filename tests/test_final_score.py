from __future__ import annotations

import pandas as pd

from pipeline.final_score import calculate_final_scores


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


def test_final_score_matches_reported_example():
    eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence = _evidence_tables()

    result = calculate_final_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )
    top = result[result["SNP"] == "rs3754446"].iloc[0]

    # 2*3 (max pathway: GSTM2=3, GSTM5=0) + 1.5*2 (eQTL) + 1.5*3 (pQTL)
    # + 1*2 (max skin expression) + 0.5*2 (max literature) = 16.5
    assert top["FINAL_SCORE"] == 16.5
    assert top["PATHWAY_SCORE"] == 3
    assert top["SKIN_EXPRESSION_SCORE"] == 2
    assert top["LITERATURE_SCORE"] == 2
    assert top["MAIN_REASON"] == "Supported by all five evidence layers"
    assert top["RANK"] == 1
    assert top["PRIORITY"] == "High"


def test_final_score_ranking_and_priority_tiers():
    eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence = _evidence_tables()

    result = calculate_final_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )

    # Scores should be sorted descending, and RANK should follow that order.
    assert list(result["FINAL_SCORE"]) == sorted(result["FINAL_SCORE"], reverse=True)
    assert list(result["RANK"]) == list(range(1, len(result) + 1))

    # 5 rows -> 2 High, 2 Medium, 1 Low (ceil(5*0.4)=2, ceil(5*0.35)=2).
    assert list(result["PRIORITY"]) == ["High", "High", "Medium", "Medium", "Low"]

    # rs_e has no evidence in any layer.
    bottom = result[result["SNP"] == "rs_e"].iloc[0]
    assert bottom["FINAL_SCORE"] == 0
    assert bottom["MAIN_REASON"] == "No supporting evidence found"


def test_final_score_preserves_domain_columns():
    tables = list(_evidence_tables())
    tables[0]["DOMAIN_TAGS"] = "oxidative_stress; inflammation"
    tables[0]["PRIMARY_DOMAIN"] = "oxidative_stress"

    result = calculate_final_scores(*tables)

    assert set(result["DOMAIN_TAGS"]) == {"oxidative_stress; inflammation"}
    assert set(result["PRIMARY_DOMAIN"]) == {"oxidative_stress"}
