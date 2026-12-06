"""Step 09 decisions, provenance, validation and deterministic I/O."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from pipeline import config
from pipeline.final_candidate_panel import (
    FINAL_PANEL_COLUMNS,
    INCLUSION_POLICY,
    PRS_NOTE,
    STATUS_MAP,
    build_final_candidate_panel,
    run_final_candidate_panel,
)
from pipeline.ld_clumping import LD_COLUMNS, ld_manifest_path


def candidates():
    ids = ["rs1", "rs2", "rs3", "rs4", "rsMissing", "rsAmbiguous", "rsUnevaluable", "rsOther"]
    return pd.DataFrame({
        "SNP": ids,
        "GENE(S)": ["NA", "GENE2", "GENE3; GENE4", "GENE4", "", "GENE5", "GENE6", "GENE7"],
        "PRIMARY_DOMAIN": ["a"] * 7 + ["b"],
        "DOMAIN_TAGS": ["a; b"] * 7 + ["b"],
        "RANK": ["1", "2", "4", "4", "5", "6", "7", "3"],
        "DOMAIN_RANK": ["1", "2", "4", "4", "5", "6", "7", "1"],
        "DOMAIN_PERCENTILE": ["1.0", "0.8", "0.5", "0.5", "0.3", "0.2", "0.0", "1.0"],
        "DOMAIN_SIZE": ["7"] * 7 + ["1"],
        "SNP_PRIORITY_SCORE": ["019.50", "18", "10.00", "10.00", "8.5", "7", "1", "11"],
        "GWAS_P_VALUE": ["1e-500", "2e-400", "1e-350", "1e-400", "", "4e-8", "1e-7", "2e-9"],
        "ORIGINAL_EVIDENCE": [f"unchanged evidence {snp}" for snp in ids],
        "LD_REFERENCE_MATCH": ["True", "True", "True", "True", "False", "False", "True", "True"],
        "LD_STATUS": ["retained", "clumped", "retained", "retained", "missing_reference",
                      "ambiguous_reference", "unevaluable_reference", "retained"],
        "LD_INDEX_SNP": ["rs1", "rs1", "rs3", "rs4", "", "", "", "rsOther"],
        "LD_R2": ["", "0.20", "", "", "", "", "", ""],
        "LD_DISTANCE_BP": ["", "500000", "", "", "", "", "", ""],
    })


def output_paths(tmp_path):
    return [tmp_path / name for name in ("input.tsv", "panel.tsv", "audit.tsv", "report.txt")]


def read_table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def write_manifest(path, threshold=0.2, window=500):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest = {
        "schema_version": 1, "output_sha256": digest, "input_sha256": "1" * 64,
        "r2_threshold": threshold, "window_kb": window,
        "reference_build_declared": "GRCh38", "reference_build_evidence": "synthetic reference",
        "reference_files": {suffix: {"target": f"fixture{suffix}", "sha256": "2" * 64, "size": 100}
                            for suffix in (".pgen", ".pvar", ".psam")},
        "ld_sample_ids": [["0", "sample1"]],
    }
    ld_manifest_path(path).write_text(json.dumps(manifest))


def test_classification_preservation_and_no_silent_loss():
    source = candidates()
    original = source.copy(deep=True)
    panel, audit = build_final_candidate_panel(source)
    assert_frame_equal(source, original)
    assert len(audit) == len(source) == audit.SNP.nunique()
    assert_frame_equal(audit[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert audit.columns.tolist() == source.columns.tolist() + FINAL_PANEL_COLUMNS
    assert audit.set_index("SNP").FINAL_PANEL_STATUS.to_dict() == {
        "rs1": "included", "rs2": "excluded_ld_redundant", "rs3": "included", "rs4": "included",
        "rsMissing": "unresolved_missing_reference", "rsAmbiguous": "unresolved_ambiguous_reference",
        "rsUnevaluable": "unresolved_unevaluable_reference", "rsOther": "included",
    }
    assert set(panel.SNP) == {"rs1", "rs3", "rs4", "rsOther"}
    assert panel.LD_STATUS.eq("retained").all()
    assert panel.FINAL_PANEL_REASON.eq("LD-retained domain representative").all()
    excluded = audit.set_index("SNP").loc["rs2"]
    assert excluded.FINAL_PANEL_REASON == (
        "Excluded because it is in LD with higher-priority retained index SNP rs1"
    )
    assert (excluded.LD_INDEX_SNP, excluded.LD_R2, excluded.LD_DISTANCE_BP) == ("rs1", "0.20", "500000")
    assert audit.FINAL_PANEL_REASON.notna().all()
    assert audit.loc[audit.FINAL_PANEL_STATUS.ne("included"),
                     ["FINAL_DOMAIN_RANK", "FINAL_DOMAIN_SIZE"]].isna().all().all()
    assert len(panel) + audit.FINAL_PANEL_STATUS.eq("excluded_ld_redundant").sum() + 3 == len(source)


def test_post_ld_ranks_are_sequential_and_original_ranks_unchanged():
    panel, audit = build_final_candidate_panel(candidates())
    assert panel.SNP.tolist() == ["rs1", "rs4", "rs3", "rsOther"]
    assert panel.FINAL_DOMAIN_RANK.tolist() == [1, 2, 3, 1]
    assert panel.FINAL_DOMAIN_SIZE.tolist() == [3, 3, 3, 1]
    assert panel.DOMAIN_RANK.tolist() == ["1", "4", "4", "1"]
    assert panel.DOMAIN_SIZE.tolist() == ["7", "7", "7", "1"]
    assert audit.SNP.tolist() == ["rs1", "rs2", "rs4", "rs3", "rsMissing", "rsAmbiguous",
                                "rsUnevaluable", "rsOther"]


@pytest.mark.parametrize("column,left,right", [
    ("DOMAIN_RANK", "2", "1"),
    ("DOMAIN_PERCENTILE", "0.4", "0.8"),
    ("SNP_PRIORITY_SCORE", "1", "2"),
    ("GWAS_P_VALUE", "1e-350", "1e-400"),
])
def test_biological_sort_keys_and_tiny_pvalues(column, left, right):
    source = candidates().iloc[[2, 3]].copy()
    for name, value in [("DOMAIN_RANK", "1"), ("DOMAIN_PERCENTILE", "1"),
                        ("SNP_PRIORITY_SCORE", "1"), ("GWAS_P_VALUE", "1e-8")]:
        source[name] = value
    source[column] = [left, right]
    panel, _ = build_final_candidate_panel(source)
    assert panel.SNP.tolist() == ["rs4", "rs3"]


def test_optional_sort_keys_can_be_absent_and_snp_breaks_ties():
    source = candidates().iloc[[2, 3]].drop(
        columns=["DOMAIN_PERCENTILE", "SNP_PRIORITY_SCORE", "GWAS_P_VALUE"]
    )
    panel, _ = build_final_candidate_panel(source.iloc[::-1])
    assert panel.SNP.tolist() == ["rs3", "rs4"]


def test_no_additional_score_or_gwas_filter():
    source = candidates().iloc[[0, 7]].copy()
    source.SNP_PRIORITY_SCORE = "0"
    source.GWAS_P_VALUE = "1"
    panel, _ = build_final_candidate_panel(source)
    assert panel.SNP.tolist() == ["rs1", "rsOther"]


@pytest.mark.parametrize("column", ["SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK", *LD_COLUMNS])
def test_missing_required_column(column):
    with pytest.raises(ValueError, match=column):
        build_final_candidate_panel(candidates().drop(columns=column))


@pytest.mark.parametrize("status", ["invalid", "", None])
def test_unknown_or_empty_ld_status(status):
    source = candidates()
    source.loc[0, "LD_STATUS"] = status
    with pytest.raises(ValueError, match="Unknown Step 08 LD_STATUS"):
        build_final_candidate_panel(source)


@pytest.mark.parametrize("row,column,value,message", [
    (0, "SNP", "rs2", "unique"),
    (0, "SNP", "", "nonempty"),
    (0, "SNP", "rs 1", "whitespace"),
    (0, "PRIMARY_DOMAIN", "", "PRIMARY_DOMAIN"),
    (0, "DOMAIN_RANK", "0", "positive integers"),
    (0, "DOMAIN_RANK", "1.5", "positive integers"),
    (0, "SNP_PRIORITY_SCORE", "inf", "finite"),
    (0, "GWAS_P_VALUE", "bad", "GWAS_P_VALUE"),
    (0, "LD_INDEX_SNP", "rs2", "Retained LD_INDEX_SNP"),
    (0, "LD_R2", "1", "non-clumped"),
    (0, "LD_DISTANCE_BP", "0", "non-clumped"),
    (0, "LD_REFERENCE_MATCH", "False", "contradicts"),
    (0, "LD_REFERENCE_MATCH", "unknown", "True or False"),
    (1, "LD_INDEX_SNP", "", "must be present"),
    (1, "LD_INDEX_SNP", None, "must be present"),
    (1, "LD_INDEX_SNP", "rsUnknown", "retained SNP in the same"),
    (1, "LD_INDEX_SNP", "rs2", "retained SNP in the same"),
    (1, "LD_INDEX_SNP", "rsOther", "same PRIMARY_DOMAIN"),
    (1, "LD_INDEX_SNP", "rsMissing", "retained SNP in the same"),
    (1, "LD_INDEX_SNP", "rs3", "must precede"),
    (1, "LD_R2", "bad", "LD_R2 must be numeric"),
    (1, "LD_R2", "", "LD_R2 must be present"),
    (1, "LD_R2", None, "LD_R2 must be present"),
    (1, "LD_R2", "inf", "LD_R2 must be present and finite"),
    (1, "LD_R2", "0.199999", "LD_R2 must be in"),
    (1, "LD_R2", "1.0001", "LD_R2 must be in"),
    (1, "LD_DISTANCE_BP", "", "LD_DISTANCE_BP must be present"),
    (1, "LD_DISTANCE_BP", "bad", "LD_DISTANCE_BP must be numeric"),
    (1, "LD_DISTANCE_BP", "-1", "nonnegative integer"),
    (1, "LD_DISTANCE_BP", "1.5", "nonnegative integer"),
    (1, "LD_DISTANCE_BP", "500001", "configured LD window"),
    (4, "LD_INDEX_SNP", "rs1", "Unresolved LD_INDEX_SNP"),
    (5, "LD_R2", "0.4", "non-clumped"),
    (6, "LD_DISTANCE_BP", "200", "non-clumped"),
    (4, "LD_REFERENCE_MATCH", "True", "contradicts"),
    (5, "LD_REFERENCE_MATCH", "True", "contradicts"),
    (6, "LD_REFERENCE_MATCH", "False", "contradicts"),
])
def test_inconsistent_rows_fail_instead_of_repairing(row, column, value, message):
    source = candidates()
    source.loc[row, column] = value
    with pytest.raises(ValueError, match=message):
        build_final_candidate_panel(source)


def test_configured_threshold_is_used(monkeypatch):
    monkeypatch.setattr(config, "LD_R2_THRESHOLD", 0.3)
    with pytest.raises(ValueError, match=r"\[0.3, 1\]"):
        build_final_candidate_panel(candidates())


def test_existing_final_metadata_is_not_overwritten():
    source = candidates()
    source["FINAL_DOMAIN_RANK"] = 1
    with pytest.raises(ValueError, match="without existing final-panel"):
        build_final_candidate_panel(source)


def test_duplicate_column_names_are_rejected():
    source = candidates()
    source = pd.concat([source, source[["SNP"]]], axis=1)
    with pytest.raises(ValueError, match="column names must be unique"):
        build_final_candidate_panel(source)


@pytest.mark.parametrize("selection", [[], [4, 5, 6]])
def test_empty_input_or_no_retained_snps_keep_audit_and_output_schema(selection):
    source = candidates().iloc[selection]
    panel, audit = build_final_candidate_panel(source)
    assert panel.empty
    assert len(audit) == len(source)
    assert panel.columns.tolist() == source.columns.tolist() + FINAL_PANEL_COLUMNS
    assert audit.FINAL_DOMAIN_RANK.isna().all()
    assert audit.FINAL_DOMAIN_SIZE.isna().all()


def test_numeric_and_boolean_dataframe_values_are_supported():
    source = candidates()
    source.LD_REFERENCE_MATCH = source.LD_REFERENCE_MATCH.eq("True")
    for column in ("DOMAIN_RANK", "DOMAIN_PERCENTILE", "SNP_PRIORITY_SCORE", "LD_R2", "LD_DISTANCE_BP"):
        source[column] = pd.to_numeric(source[column])
    panel, audit = build_final_candidate_panel(source)
    assert len(panel) == 4
    assert_frame_equal(audit[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))


def test_runner_writes_precise_reproducible_tables_and_qc(tmp_path, monkeypatch):
    input_path, output_path, audit_path, report_path = output_paths(tmp_path)
    source = candidates()
    source.to_csv(input_path, sep="\t", index=False)
    write_manifest(input_path, threshold=0.15, window=750)
    before = input_path.read_bytes()
    for name, path in [("STEP8_OUTPUT", input_path), ("STEP9_OUTPUT", output_path),
                       ("STEP9_AUDIT", audit_path), ("STEP9_REPORT", report_path)]:
        monkeypatch.setattr(config, name, path)
    monkeypatch.setattr(config, "LD_R2_THRESHOLD", 0.9)
    monkeypatch.setattr(config, "LD_WINDOW_KB", 1)
    panel = run_final_candidate_panel()
    audit = read_table(audit_path)
    assert len(panel) == len(read_table(output_path)) == 4
    assert len(audit) == 8
    assert_frame_equal(audit[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert audit.set_index("SNP").loc["rs1", "GWAS_P_VALUE"] == "1e-500"
    assert audit.set_index("SNP").loc["rs1", "GENE(S)"] == "NA"
    assert audit.set_index("SNP").loc["rs1", "SNP_PRIORITY_SCORE"] == "019.50"
    assert input_path.read_bytes() == before
    report = report_path.read_text()
    for expected in [INCLUSION_POLICY, PRS_NOTE, hashlib.sha256(before).hexdigest(),
                     "Total Step 08 SNPs: 8", "Included SNPs: 4", "LD-redundant excluded SNPs: 1",
                     "Missing-reference unresolved SNPs: 1", "Ambiguous-reference unresolved SNPs: 1",
                     "Unevaluable-reference unresolved SNPs: 1", "Total unresolved SNPs: 3",
                     "LD consistency checks: r2 >= 0.15, distance <= 750 kb",
                     "Output panel size: 4", "Audit rows: 8", "a\t7\t3\t1\t1\t1\t1\t3",
                     "b\t1\t1\t0\t0\t0\t0\t0", "Panel output:", "Audit output:", "Report output:"]:
        assert expected in report
    first = [path.read_bytes() for path in [output_path, audit_path, report_path]]
    run_final_candidate_panel()
    assert first == [path.read_bytes() for path in [output_path, audit_path, report_path]]
    shuffled_panel, shuffled_audit = build_final_candidate_panel(
        source.sample(frac=1, random_state=9), r2_threshold=0.15, window_kb=750,
    )
    assert_frame_equal(panel, shuffled_panel)
    assert_frame_equal(read_table(audit_path), shuffled_audit.astype("string").fillna("").astype(str))


def test_duplicate_tsv_header_is_not_silently_mangled(tmp_path):
    paths = output_paths(tmp_path)
    paths[0].write_text("SNP\tSNP\nrs1\trs1\n")
    with pytest.raises(ValueError, match="column names must be unique"):
        run_final_candidate_panel(*paths)
    assert all(not path.exists() for path in paths[1:])


def test_invalid_input_does_not_write_outputs(tmp_path):
    paths = output_paths(tmp_path)
    source = candidates()
    source.loc[1, "LD_INDEX_SNP"] = ""
    source.to_csv(paths[0], sep="\t", index=False)
    write_manifest(paths[0])
    with pytest.raises(ValueError, match="Clumped LD_INDEX_SNP"):
        run_final_candidate_panel(*paths)
    assert all(not path.exists() for path in paths[1:])


def test_missing_input_and_colliding_output_paths_fail_clearly(tmp_path):
    paths = output_paths(tmp_path)
    with pytest.raises(FileNotFoundError, match="Run Step 08 first"):
        run_final_candidate_panel(*paths)
    candidates().to_csv(paths[0], sep="\t", index=False)
    before = paths[0].read_bytes()
    with pytest.raises(ValueError, match="paths must be distinct"):
        run_final_candidate_panel(paths[0], paths[0], paths[2], paths[3])
    with pytest.raises(ValueError, match="paths must be distinct"):
        run_final_candidate_panel(paths[0], paths[1], paths[1], paths[3])
    assert paths[0].read_bytes() == before


def test_standalone_cli_custom_paths_and_clear_error(tmp_path):
    paths = output_paths(tmp_path)
    candidates().to_csv(paths[0], sep="\t", index=False)
    write_manifest(paths[0])
    command = [sys.executable, "-m", "pipeline.final_candidate_panel"]
    for option, path in zip(["--input", "--output", "--audit", "--report"], paths):
        command.extend([option, str(path)])
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert len(read_table(paths[1])) == 4
    assert len(read_table(paths[2])) == 8
    paths[0].unlink()
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 1
    assert "Step 09 error: Missing Step 08 input" in result.stderr
    assert "Traceback" not in result.stderr


def test_current_step_eight_snapshot_regression():
    """Dataset counts are expectations here, never selection rules in production."""
    input_path = Path(__file__).resolve().parents[1] / "results" / "08_domain_ld_clumped_snps.tsv"
    source = read_table(input_path)
    panel, audit = build_final_candidate_panel(source)
    assert len(source) == len(audit) == 267
    assert len(panel) == 140
    assert audit.FINAL_PANEL_STATUS.value_counts().to_dict() == {
        "included": 140, "excluded_ld_redundant": 90, "unresolved_missing_reference": 18,
        "unresolved_ambiguous_reference": 12, "unresolved_unevaluable_reference": 7,
    }
    assert panel.groupby("PRIMARY_DOMAIN").size().to_dict() == {
        "extracellular_matrix": 3, "genomic_stability": 50, "inflammation": 16,
        "mitochondrial_function": 10, "oxidative_stress": 20, "pigmentation": 41,
    }
    assert_frame_equal(audit[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert panel.LD_STATUS.eq("retained").all()
    assert set(audit.FINAL_PANEL_STATUS) == set(STATUS_MAP.values())

def test_stale_or_missing_manifest_prevents_panel_publication(tmp_path):
    paths = output_paths(tmp_path)
    candidates().to_csv(paths[0], sep="\t", index=False)
    with pytest.raises(FileNotFoundError, match="Missing Step 08 manifest"):
        run_final_candidate_panel(*paths)
    write_manifest(paths[0])
    paths[0].write_bytes(paths[0].read_bytes().replace(b"019.50", b"018.50"))
    with pytest.raises(ValueError, match="output SHA256 does not match"):
        run_final_candidate_panel(*paths)
    assert all(not path.exists() for path in paths[1:])
