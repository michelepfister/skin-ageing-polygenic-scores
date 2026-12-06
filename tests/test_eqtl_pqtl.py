from __future__ import annotations

import gzip

import pandas as pd

from pipeline import config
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


def test_nonsignificant_match_does_not_earn_bonus_and_missing_sources_are_recorded(tmp_path):
    for filename, pvalue in zip(config.GTEX_EQTL_EGENE_FILES.values(), ["5e-6", "0.5"]):
        with gzip.open(tmp_path / filename, "wt") as handle:
            handle.write("gene_name\trs_id_dbSNP155_GRCh38p13\tpval_nominal\n")
            handle.write(f"GSTM2\trs3754446\t{pvalue}\n")
    source = _filtered_snps().assign(SOURCE_NOTE="NA", GWAS_P_VALUE="1e-450")
    result = build_eqtl_pqtl_table(source, gtex_eqtl_dir=tmp_path, pqtl_dir=tmp_path / "missing")
    row = result.iloc[0]
    assert row.EQTL_NUM_HITS == 2
    assert row.EQTL_SCORE == 2
    assert row.EQTL_SOURCE_STATUS.startswith("missing files:")
    assert row.PQTL_SOURCE_STATUS == "no source files"
    pd.testing.assert_frame_equal(result[source.columns], source)
