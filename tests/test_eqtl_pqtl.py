from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from pipeline import config
from pipeline.eQTL_pQTL import (
    EQTL_NO_MATCH_REASON,
    EQTL_NO_POSITION_REASON,
    build_eqtl_pqtl_table,
)

SUN, NOT_SUN, FIBRO = config.GTEX_EQTL_SIGNIF_PAIR_FILES


def _filtered_snps() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "SNP": [
                "rs3754446", "rs1695", "rs6088655", "rs3815026", "rs929166",
                "rs500", "rs600", "rs700", "rs800", "rs900", "rs901",
            ],
            "GENE(S)": [
                "GSTM2", "GSTP1", "GSS", "GSTM2, GSTM1", "GSTM5", "GENEA", "GENEB", "GENEC", "GENED",
                "GENEE", "GENEF",
            ],
            "GWAS_P_VALUE": ["1E-145", "5E-15", "2E-14", "4E-305", "9E-40"] + ["1E-9"] * 6,
            "CHR_ID": ["1", "11", "20", "1", "1", "X", "2", "", "19", "17", "17"],
            "CHR_POS": ["100", "200", "300", "400", "500", "600", "700", "", "900", "1001", "2000"],
            "STRONGEST_SNP_RISK_ALLELE": [
                "rs3754446-A", "rs1695-G", "rs6088655-?", "rs3815026-T", "rs929166-C",
                "rs500-?", "rs600-CA", "rs700-?", "rs800-C", "rs900-TA", "rs901-?",
            ],
        }
    )


def _write_pairs(path: Path, rows: list[tuple[str, str, float]]) -> None:
    pd.DataFrame(rows, columns=["variant_id", "gene_id", "pval_nominal"]).assign(
        tss_distance=0, pval_nominal_threshold=1e-3,
    ).to_parquet(path, index=False)


def _write_egenes(path: Path, genes: dict[str, str]) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write("gene_id\tgene_name\trs_id_dbSNP155_GRCh38p13\tpval_nominal\n")
        for gene_id, name in genes.items():
            handle.write(f"{gene_id}\t{name}\trs1\t1e-5\n")


def _write_pqtl(path: Path, rows: list[tuple[str, str]]) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write("Chrom\tPos\trsids\tPval\n")
        for rsids, pval in rows:
            handle.write(f"chr1\t1\t{rsids}\t{pval}\n")


@pytest.fixture
def qtl_dirs(tmp_path: Path) -> tuple[Path, Path]:
    gtex, pqtl = tmp_path / "GTEx_eQTL", tmp_path / "pQTL"
    gtex.mkdir()
    pqtl.mkdir()
    pairs = {
        SUN: [
            ("chr1_100_A_G_b38", "ENSG1.1", 5e-6),     # rs3754446, tissue 1 of 2
            ("chr11_200_A_G_b38", "ENSG2.1", 1e-9),    # rs1695, single tissue, very strong
            ("chrX_600_C_T_b38", "ENSG3.1", 1e-4),     # rs500, unknown risk allele, weak
        ],
        NOT_SUN: [
            ("chr1_100_A_G_b38", "ENSG1.1", 8e-6),     # rs3754446, tissue 2 of 2
            ("chr1_100_A_G_b38", "ENSG9.1", 2e-5),     # same SNP, second target gene
        ],
        FIBRO: [
            ("chr2_700_C_T_b38", "ENSG4.1", 1e-12),    # rs600 position, but risk allele CA is absent
            ("chr20_301_A_G_b38", "ENSG5.1", 1e-12),   # neighbouring position, not rs6088655
            ("chr19_900_T_G_b38", "ENSG6.1", 2e-7),    # rs800: risk allele C reported on the other strand
            ("chr17_1000_TA_T_b38", "ENSG7.1", 7e-9),  # rs900: deletion anchored one base earlier
            ("chr17_2000_CA_C_b38", "ENSG8.1", 1e-9),  # anchored at rs901's own position: different event
        ],
    }
    for filename, rows in pairs.items():
        _write_pairs(gtex / config.GTEX_EQTL_SIGNIF_PAIR_FILES[filename], rows)
    for filename in config.GTEX_EQTL_EGENE_FILES.values():
        _write_egenes(gtex / filename, {"ENSG1.1": "GSTM2", "ENSG2.1": "GSTP1", "ENSG9.1": "GSTM1"})
    _write_pqtl(pqtl / "1000_1_GSTP1_Test_Protein.txt.gz", [
        ("rs1695", "3e-9"), ("rs3815026", "2e-8"), ("rs99999999", "0.5"), ("rs111,rs929166", "4e-12"),
    ])
    _write_pqtl(pqtl / "2000_2_GSTM2_Test_Protein2.txt.gz", [
        ("rs3815026", "2e-6"), ("rs3754446", "0.03"), ("rs6088655", "1e-7"),
    ])
    return gtex, pqtl


@pytest.fixture
def result(qtl_dirs) -> pd.DataFrame:
    gtex, pqtl = qtl_dirs
    table = build_eqtl_pqtl_table(_filtered_snps(), gtex_eqtl_dir=gtex, pqtl_dir=pqtl)
    return table.set_index("SNP", drop=False)


def test_eqtl_multi_tissue_bonus_uses_all_significant_pairs(result):
    row = result.loc["rs3754446"]
    assert row["EQTL"] == "Yes"
    assert row["EQTL_NUM_HITS"] == 3
    assert row["EQTL_MATCHED_TISSUES"] == "Sun-exposed skin (lower leg); Non-sun-exposed skin (suprapubic)"
    assert row["EQTL_GENES"] == "GSTM2; GSTM1"
    assert row["EQTL_MIN_PVALUE"] == 5e-6
    assert row["EQTL_SCORE"] == 3  # tier 2 (p=5e-6) + multi-tissue bonus
    assert row["EQTL_REASON"] == "Strong eQTL evidence across multiple tissues"


def test_eqtl_single_tissue_tiers_without_bonus(result):
    strong = result.loc["rs1695"]
    assert (strong["EQTL_SCORE"], strong["EQTL_REASON"]) == (3, "Very strong eQTL evidence")
    weak = result.loc["rs500"]
    assert weak["EQTL_MATCHED_TISSUES"] == "Sun-exposed skin (lower leg)"
    assert weak["EQTL_GENES"] == "ENSG3.1"  # no gene symbol available: GTEx ID is kept
    assert (weak["EQTL_SCORE"], weak["EQTL_REASON"]) == (1, "Weak eQTL evidence")


def test_eqtl_requires_same_position_and_a_matching_known_allele(result):
    assert result.loc["rs600", "EQTL"] == "No"  # same position, risk allele CA is neither ref nor alt
    assert result.loc["rs6088655", "EQTL"] == "No"  # GTEx variant one base away
    assert result.loc["rs6088655", "EQTL_REASON"] == EQTL_NO_MATCH_REASON
    assert result.loc["rs700", "EQTL_REASON"] == EQTL_NO_POSITION_REASON
    assert result.loc["rs700", "EQTL_SCORE"] == 0


def test_eqtl_matches_indels_at_their_vcf_anchor_position(result):
    row = result.loc["rs900"]
    assert (row["EQTL"], row["EQTL_SCORE"], row["EQTL_REASON"]) == ("Yes", 3, "Very strong eQTL evidence")
    assert result.loc["rs901", "EQTL"] == "No"


def test_eqtl_accepts_risk_allele_reported_on_the_opposite_strand(result):
    row = result.loc["rs800"]
    assert (row["EQTL"], row["EQTL_SCORE"], row["EQTL_REASON"]) == ("Yes", 2, "Strong eQTL evidence")


def test_pqtl_requires_genome_wide_significance(result):
    very_strong = result.loc["rs1695"]
    assert (very_strong["PQTL"], very_strong["PQTL_SCORE"]) == ("Yes", 3)
    assert very_strong["PQTL_REASON"] == "Very strong pQTL evidence"

    strong = result.loc["rs3815026"]  # 2e-8 in one protein, 2e-6 in another
    assert (strong["PQTL"], strong["PQTL_SCORE"]) == ("Yes", 2)
    assert strong["PQTL_MATCHED_FILES"] == "GSTP1:Test Protein; GSTM2:Test Protein2"
    assert strong["PQTL_SIGNIFICANT_FILES"] == "GSTP1:Test Protein"

    for rsid in ["rs3754446", "rs6088655"]:  # nominal (0.03) and suggestive (1e-7) matches only
        row = result.loc[rsid]
        assert (row["PQTL"], row["PQTL_SCORE"]) == ("No", 0)
        assert row["PQTL_REASON"] == config.PQTL_NOT_SIGNIFICANT_REASON
        assert row["PQTL_NUM_HITS"] == 1
        assert row["PQTL_SIGNIFICANT_FILES"] == ""
    assert result.loc["rs6088655", "PQTL_MIN_PVALUE"] == 1e-7


def test_pqtl_matches_rsids_listed_together_in_one_row(result):
    row = result.loc["rs929166"]
    assert (row["PQTL"], row["PQTL_SCORE"], row["PQTL_NUM_HITS"]) == ("Yes", 3, 1)


def test_pqtl_without_any_match(result):
    row = result.loc["rs500"]
    assert (row["PQTL"], row["PQTL_SCORE"]) == ("No", 0)
    assert row["PQTL_REASON"] == config.PQTL_NO_MATCH_REASON


def test_source_status_and_input_columns_are_preserved(qtl_dirs, tmp_path):
    gtex, _ = qtl_dirs
    (gtex / config.GTEX_EQTL_SIGNIF_PAIR_FILES[FIBRO]).unlink()
    source = _filtered_snps().assign(SOURCE_NOTE="NA", GWAS_P_VALUE="1e-450")
    result = build_eqtl_pqtl_table(source, gtex_eqtl_dir=gtex, pqtl_dir=tmp_path / "missing")
    row = result.iloc[0]
    assert row.EQTL_SOURCE_STATUS == "missing files: " + config.GTEX_EQTL_SIGNIF_PAIR_FILES[FIBRO]
    assert row.PQTL_SOURCE_STATUS == "no source files"
    assert row.EQTL_MULTI_TISSUE_METHOD == config.EQTL_MULTI_TISSUE_METHOD
    pd.testing.assert_frame_equal(result[source.columns], source)


def test_complete_sources_report_all_files_scanned(result):
    assert set(result["EQTL_SOURCE_STATUS"]) == {"all configured files scanned"}
    assert result["PQTL_SOURCE_STATUS"].iloc[0].startswith("scanned available files: 1000_1_GSTP1")
