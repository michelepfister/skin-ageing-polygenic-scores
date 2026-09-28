from __future__ import annotations

import pandas as pd

from pipeline.eQTL_pQTL import build_eqtl_pqtl_table


def _filtered_snps() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "SNP": ["rs3754446", "rs1695", "rs6088655", "rs3815026", "rs929166"],
            "GENE(S)": ["GSTM2", "GSTP1", "GSS", "GSTM2, GSTM1", "GSTM5"],
            "GWAS_P_VALUE": ["1E-145", "5E-15", "2E-14", "4E-305", "9E-40"],
        }
    )


def test_eqtl_multi_tissue_bonus_applied(gtex_eqtl_dir_sample, pqtl_dir_sample):
    result = build_eqtl_pqtl_table(
        _filtered_snps(), gtex_eqtl_dir=gtex_eqtl_dir_sample, pqtl_dir=pqtl_dir_sample
    )
    row = result[result["SNP"] == "rs3754446"].iloc[0]

    assert row["EQTL"] == "Yes"
    assert row["EQTL_NUM_HITS"] == 2
    assert row["EQTL_SCORE"] == 3  # tier 2 (p=5e-6) + multi-tissue bonus, capped at 3
    assert row["PQTL"] == "No"
    assert row["PQTL_SCORE"] == 0


def test_pqtl_very_strong_evidence(gtex_eqtl_dir_sample, pqtl_dir_sample):
    result = build_eqtl_pqtl_table(
        _filtered_snps(), gtex_eqtl_dir=gtex_eqtl_dir_sample, pqtl_dir=pqtl_dir_sample
    )
    row = result[result["SNP"] == "rs1695"].iloc[0]

    assert row["EQTL"] == "Yes"
    assert row["EQTL_SCORE"] == 3  # single tissue, very strong p-value, no bonus
    assert row["PQTL"] == "Yes"
    assert row["PQTL_SCORE"] == 3
    assert row["PQTL_REASON"] == "Very strong pQTL evidence"


def test_qtl_match_but_not_significant_scores_zero(gtex_eqtl_dir_sample, pqtl_dir_sample):
    result = build_eqtl_pqtl_table(
        _filtered_snps(), gtex_eqtl_dir=gtex_eqtl_dir_sample, pqtl_dir=pqtl_dir_sample
    )
    row = result[result["SNP"] == "rs6088655"].iloc[0]

    assert row["EQTL"] == "Yes"
    assert row["EQTL_SCORE"] == 0
    assert row["PQTL"] == "No"
    assert row["PQTL_REASON"] == "No matching pQTL found in available proteomics files"


def test_pqtl_weak_and_strong_tiers(gtex_eqtl_dir_sample, pqtl_dir_sample):
    result = build_eqtl_pqtl_table(
        _filtered_snps(), gtex_eqtl_dir=gtex_eqtl_dir_sample, pqtl_dir=pqtl_dir_sample
    )

    strong_row = result[result["SNP"] == "rs3815026"].iloc[0]
    assert strong_row["PQTL_SCORE"] == 2

    weak_row = result[result["SNP"] == "rs929166"].iloc[0]
    assert weak_row["PQTL_SCORE"] == 1
