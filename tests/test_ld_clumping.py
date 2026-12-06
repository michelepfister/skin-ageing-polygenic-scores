"""Step 08 scientific selection and small-fixture I/O tests.

The fixtures do not use or require the full 1000 Genomes reference panel.
"""
from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from pipeline import ld_clumping
from pipeline.ld_clumping import ReferenceVariant, select_domain_snps

LD_COLUMNS = ["LD_REFERENCE_MATCH", "LD_STATUS", "LD_INDEX_SNP", "LD_R2", "LD_DISTANCE_BP"]


def candidates(ids=("rs1", "rs2"), domains=None, ranks=None):
    size = len(ids)
    return pd.DataFrame({
        "SNP": list(ids),
        "PRIMARY_DOMAIN": domains if domains is not None else ["inflammation"] * size,
        "DOMAIN_RANK": ranks if ranks is not None else list(range(1, size + 1)),
        "DOMAIN_PERCENTILE": [1 - i / max(size - 1, 1) for i in range(size)],
        "SNP_PRIORITY_SCORE": list(range(size, 0, -1)),
        "GWAS_P_VALUE": [1e-8] * size,
        "DOMAIN_SIZE": [size] * size,
        "ORIGINAL_ANNOTATION": [f"original {snp}" for snp in ids],
    })


def reference(ids=("rs1", "rs2")):
    return {snp: ReferenceVariant("1", 1000 + i * 100, "A", "G")
            for i, snp in enumerate(ids)}


@pytest.mark.parametrize("r2,expected", [(0.91, "clumped"), (0.20, "clumped"),
                                         (0.199999, "retained"), (0.0, "retained")])
def test_high_low_ld_and_inclusive_threshold(r2, expected):
    result = select_domain_snps(candidates(), reference(), {("rs1", "rs2"): r2},
                                r2_threshold=0.20, window_kb=500).set_index("SNP")
    assert result.loc["rs1", "LD_STATUS"] == "retained"
    assert result.loc["rs1", "LD_INDEX_SNP"] == "rs1"
    assert result.loc["rs2", "LD_STATUS"] == expected
    assert result.LD_REFERENCE_MATCH.all()
    if expected == "clumped":
        assert result.loc["rs2", "LD_INDEX_SNP"] == "rs1"
        assert result.loc["rs2", "LD_R2"] == pytest.approx(r2)
        assert result.loc["rs2", "LD_DISTANCE_BP"] == 100
    else:
        assert result.loc["rs2", "LD_INDEX_SNP"] == "rs2"
        assert pd.isna(result.loc["rs2", "LD_R2"])
        assert pd.isna(result.loc["rs2", "LD_DISTANCE_BP"])
    assert pd.isna(result.loc["rs1", "LD_R2"])
    assert pd.isna(result.loc["rs1", "LD_DISTANCE_BP"])


def test_custom_r2_threshold_controls_decision():
    result = select_domain_snps(candidates(), reference(), {("rs1", "rs2"): 0.5},
                                r2_threshold=0.7)
    assert result.LD_STATUS.tolist() == ["retained", "retained"]


def test_gwas_tie_break_preserves_pvalues_below_float_range():
    source = candidates(("rs1", "rs2"), ranks=[1, 1])
    source["DOMAIN_PERCENTILE"] = 1
    source["SNP_PRIORITY_SCORE"] = 5
    source["GWAS_P_VALUE"] = ["1e-400", "1e-500"]
    result = select_domain_snps(source, reference(), {("rs1", "rs2"): 0.9})
    assert result.SNP.tolist() == ["rs2", "rs1"]
    assert result.LD_INDEX_SNP.tolist() == ["rs2", "rs2"]
    assert result.GWAS_P_VALUE.tolist() == ["1e-500", "1e-400"]


def test_high_ld_does_not_cross_primary_domains():
    source = candidates(domains=["inflammation", "oxidative_stress"], ranks=[1, 1])
    result = select_domain_snps(source, reference(), {("rs1", "rs2"): 1.0})
    assert result.LD_STATUS.tolist() == ["retained", "retained"]
    assert result.LD_INDEX_SNP.tolist() == result.SNP.tolist()


def test_missing_reference_snp_is_audited_without_ld_values():
    source = candidates(("rs1", "rs2", "rsMissing"))
    result = select_domain_snps(source, reference(), {("rs1", "rs2"): 0.9})
    missing = result.set_index("SNP").loc["rsMissing"]
    assert len(result) == len(source)
    assert not missing.LD_REFERENCE_MATCH
    assert missing.LD_STATUS == "missing_reference"
    assert pd.isna(missing.LD_INDEX_SNP) or missing.LD_INDEX_SNP == ""
    assert pd.isna(missing.LD_R2)
    assert pd.isna(missing.LD_DISTANCE_BP)


def test_multiple_ld_blocks_and_clumped_snps_never_become_indices():
    source = candidates(("rs1", "rs2", "rs3", "rs4", "rs5", "rs6"))
    # rs2 is removed by rs1; its correlation with rs3 cannot remove rs3.
    pairs = {("rs1", "rs2"): 0.8, ("rs2", "rs3"): 0.9,
             ("rs3", "rs4"): 0.7, ("rs5", "rs6"): 0.95}
    result = select_domain_snps(source, reference(source.SNP), pairs)
    assert result.LD_STATUS.tolist() == ["retained", "clumped"] * 3
    assert result.LD_INDEX_SNP.tolist() == ["rs1", "rs1", "rs3", "rs3", "rs5", "rs5"]
    assert result.loc[result.LD_STATUS == "clumped", "LD_R2"].tolist() == [0.8, 0.7, 0.95]


def test_first_prioritized_retained_index_wins_when_two_indices_are_possible():
    source = candidates(("rs1", "rs2", "rs3"))
    result = select_domain_snps(source, reference(source.SNP),
                                {("rs2", "rs3"): 0.99, ("rs1", "rs3"): 0.25})
    assert result.LD_STATUS.tolist() == ["retained", "retained", "clumped"]
    assert result.iloc[2].LD_INDEX_SNP == "rs1"
    assert result.iloc[2].LD_R2 == pytest.approx(0.25)


@pytest.mark.parametrize("chrom,position,expected", [
    ("1", 501000, "clumped"),  # Exactly 500 kb from the index.
    ("1", 501001, "retained"),
    ("2", 1100, "retained"),
])
def test_reference_coordinates_control_window_and_chromosome(chrom, position, expected):
    variants = reference()
    variants["rs2"] = ReferenceVariant(chrom, position, "A", "G")
    result = select_domain_snps(candidates(), variants, {("rs1", "rs2"): 0.9},
                                window_kb=500)
    assert result.iloc[1].LD_STATUS == expected


def test_custom_window_controls_decision():
    result = select_domain_snps(candidates(), reference(), {("rs1", "rs2"): 0.9},
                                window_kb=0.05)
    assert result.LD_STATUS.tolist() == ["retained", "retained"]


@pytest.mark.parametrize("criterion,preferred,other", [
    ("DOMAIN_RANK", 1, 2),
    ("DOMAIN_PERCENTILE", 0.8, 0.7),
    ("SNP_PRIORITY_SCORE", 8.0, 7.0),
    ("GWAS_P_VALUE", 1e-10, 1e-8),
])
def test_each_tie_breaker_obeys_priority_order(criterion, preferred, other):
    source = candidates(("rsA", "rsB"), ranks=[1, 1])
    for column, value in [("DOMAIN_PERCENTILE", 1.0), ("SNP_PRIORITY_SCORE", 8.0),
                          ("GWAS_P_VALUE", 1e-8)]:
        source[column] = value
    source[criterion] = [other, preferred]
    # rsA has the lexicographic advantage, but the higher criterion wins.
    result = select_domain_snps(source, reference(source.SNP), {("rsA", "rsB"): 1.0})
    assert result.SNP.tolist() == ["rsB", "rsA"]
    assert result.LD_STATUS.tolist() == ["retained", "clumped"]
    assert result.LD_INDEX_SNP.tolist() == ["rsB", "rsB"]


def test_biological_rank_overrides_other_tie_breakers():
    source = candidates(("rsA", "rsB"), ranks=[2, 1])
    source["DOMAIN_PERCENTILE"] = [1.0, 0.5]
    source["SNP_PRIORITY_SCORE"] = [100.0, 1.0]
    source["GWAS_P_VALUE"] = [1e-100, 0.01]
    result = select_domain_snps(source, reference(source.SNP), {("rsA", "rsB"): 0.8})
    assert result.SNP.tolist() == ["rsB", "rsA"]
    assert result.LD_INDEX_SNP.tolist() == ["rsB", "rsB"]


def test_lexicographic_tie_breaker_without_optional_columns():
    source = candidates(("rsB", "rsA"), ranks=[1, 1])[
        ["SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK"]
    ]
    result = select_domain_snps(source, reference(source.SNP), {("rsA", "rsB"): 0.8})
    assert result.SNP.tolist() == ["rsA", "rsB"]
    assert result.LD_INDEX_SNP.tolist() == ["rsA", "rsA"]


@pytest.mark.parametrize("column,value", [("DOMAIN_PERCENTILE", 0.0),
                                         ("SNP_PRIORITY_SCORE", 0.0), ("GWAS_P_VALUE", 1.0)])
def test_missing_optional_tie_values_sort_last(column, value):
    source = candidates(("rsA", "rsB"), ranks=[1, 1])
    source["DOMAIN_PERCENTILE"] = 0.0
    source["SNP_PRIORITY_SCORE"] = 0.0
    source["GWAS_P_VALUE"] = 1.0
    source[column] = [None, value]
    result = select_domain_snps(source, reference(source.SNP), {("rsA", "rsB"): 0.9})
    assert result.SNP.tolist() == ["rsB", "rsA"]


def test_original_columns_values_rows_and_input_are_preserved():
    source = candidates(("rs3", "rs1", "rs2"), ranks=[3, 1, 2])
    source["DOMAIN_RANK"] = source.DOMAIN_RANK.astype(str)
    source["DOMAIN_PERCENTILE"] = [None, "1.0000", "0.5000"]
    source["SNP_PRIORITY_SCORE"] = [None, "010.0", "2.5"]
    source["GWAS_P_VALUE"] = [None, "1e-10", "0.00001"]
    before = source.copy(deep=True)
    result = select_domain_snps(source, reference(("rs1", "rs2")), {("rs1", "rs2"): 0.9})
    assert len(result) == len(source) == result.SNP.nunique()
    assert result.columns.tolist() == source.columns.tolist() + LD_COLUMNS
    assert_frame_equal(result[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert_frame_equal(source, before)


def test_output_is_deterministic_for_input_and_ld_pair_order():
    source = candidates(("rsC", "rsB", "rsA", "rsD", "rsE"),
                        domains=["zeta", "alpha", "alpha", "zeta", "alpha"],
                        ranks=[2, 1, 1, 1, 2])
    source["DOMAIN_PERCENTILE"] = 1.0
    source["SNP_PRIORITY_SCORE"] = 10.0
    pairs = {("rsC", "rsD"): 0.9, ("rsA", "rsB"): 0.8}
    variants = reference(source.SNP)
    expected = select_domain_snps(source, variants, pairs)
    assert expected.SNP.tolist() == ["rsA", "rsB", "rsE", "rsD", "rsC"]
    for seed in (0, 1, 52):
        result = select_domain_snps(source.sample(frac=1, random_state=seed),
                                    dict(reversed(list(variants.items()))),
                                    dict(reversed(list(pairs.items()))))
        assert_frame_equal(result, expected)


def test_singleton_and_all_missing_domains():
    source = candidates(("rs1", "rsMissing"), domains=["one", "two"], ranks=[1, 1])
    result = select_domain_snps(source, reference(("rs1",)), {})
    assert result.LD_STATUS.tolist() == ["retained", "missing_reference"]
    assert result.iloc[0].LD_INDEX_SNP == "rs1"


def test_empty_input_preserves_schema():
    source = candidates().iloc[:0]
    result = select_domain_snps(source, {}, {})
    assert result.empty
    assert result.columns.tolist() == source.columns.tolist() + LD_COLUMNS


@pytest.mark.parametrize("column", ["SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK"])
def test_missing_required_columns_raise_helpful_errors(column):
    with pytest.raises(ValueError, match=column):
        select_domain_snps(candidates().drop(columns=column), reference(), {})


@pytest.mark.parametrize("column,value", [
    ("SNP", None), ("SNP", ""), ("SNP", " "),
    ("PRIMARY_DOMAIN", None), ("PRIMARY_DOMAIN", ""), ("PRIMARY_DOMAIN", " "),
    ("DOMAIN_RANK", None), ("DOMAIN_RANK", "bad"), ("DOMAIN_RANK", 0),
    ("DOMAIN_RANK", -1), ("DOMAIN_RANK", 1.5), ("DOMAIN_RANK", float("inf")),
    ("DOMAIN_PERCENTILE", "bad"), ("DOMAIN_PERCENTILE", -0.1),
    ("DOMAIN_PERCENTILE", 1.1), ("DOMAIN_PERCENTILE", float("inf")),
    ("SNP_PRIORITY_SCORE", "bad"), ("SNP_PRIORITY_SCORE", float("inf")),
    ("GWAS_P_VALUE", "bad"), ("GWAS_P_VALUE", -0.1),
    ("GWAS_P_VALUE", 1.1), ("GWAS_P_VALUE", float("inf")),
])
def test_malformed_input_values_are_rejected(column, value):
    source = candidates()
    source[column] = source[column].astype(object)
    source.loc[0, column] = value
    with pytest.raises(ValueError):
        select_domain_snps(source, reference(), {})


def test_duplicate_snp_identifiers_across_domains_are_rejected():
    source = candidates(("rs1", "rs1"), domains=["one", "two"], ranks=[1, 1])
    with pytest.raises(ValueError, match="(?i)(unique|duplicate)"):
        select_domain_snps(source, reference(("rs1",)), {})


@pytest.mark.parametrize("kwargs", [{"r2_threshold": -0.1}, {"r2_threshold": 1.1},
                                   {"r2_threshold": float("nan")},
                                   {"window_kb": -1}, {"window_kb": float("inf")}])
def test_invalid_ld_parameters_are_rejected(kwargs):
    with pytest.raises(ValueError):
        select_domain_snps(candidates(), reference(), {}, **kwargs)


@pytest.fixture
def mock_plink(monkeypatch):
    """Mock the subprocess boundary, including candidate validation and LD output."""
    calls = []

    def run(command, **kwargs):
        calls.append(command)
        if "--version" in command:
            output = "PLINK v2.0.0-test\n"
        elif "--help" in command:
            output = "--r2-unphased --ld-window-kb --ld-window-r2 --write-snplist --freq\n"
        else:
            directory = Path(kwargs["cwd"])
            snps = (directory / "candidates.txt").read_text().splitlines()
            (directory / "ld.snplist").write_text("\n".join(snps) + "\n")
            (directory / "ld.acount").write_text(
                "#CHROM\tID\tREF\tALT\tREF_CT\tALT_CTS\tOBS_CT\n"
                + "".join(f"1\t{snp}\tA\tG\t63\t63\t126\n" for snp in snps)
            )
            (directory / "ld.log").write_text("Mock PLINK log\n")
            lines = ["#CHROM_A\tPOS_A\tID_A\tCHROM_B\tPOS_B\tID_B\tUNPHASED_R2"]
            for i, a in enumerate(snps):
                for b in snps[i + 1:]:
                    a_position = 900 + int(a.removeprefix("rs")) * 100
                    b_position = 900 + int(b.removeprefix("rs")) * 100
                    lines.append(f"1\t{a_position}\t{a}\t1\t{b_position}\t{b}\t0.8")
            (directory / "ld.vcor").write_text("\n".join(lines[:1] + list(reversed(lines[1:]))) + "\n")
            output = "Mock PLINK candidate extraction and LD completed\n"
        return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")

    monkeypatch.setattr(ld_clumping.shutil, "which", lambda _: "/mock/plink2")
    monkeypatch.setattr(ld_clumping.subprocess, "run", run)
    return calls


@pytest.fixture
def small_panel(tmp_path):
    prefix = tmp_path / "reference" / "tiny"
    prefix.parent.mkdir()
    # Genotype contents are owned by the mocked PLINK boundary in these tests.
    Path(f"{prefix}.pgen").write_bytes(b"mock genotype data")
    Path(f"{prefix}.psam").write_text("#IID\tSEX\n" + "".join(f"sample{i}\t0\n" for i in range(63)))
    Path(f"{prefix}.pvar").write_text(
        "##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\n"
        + "".join(f"1\t{900 + i * 100}\trs{i}\tA\tG\n" for i in range(1, 5))
    )
    return prefix


def runner_paths(tmp_path, small_panel):
    return dict(input_path=tmp_path / "07.tsv", output_path=tmp_path / "08.tsv",
                report_path=tmp_path / "08_report.txt", reference_prefix=small_panel,
                intermediate_dir=tmp_path / "intermediate", plink="plink2")


def test_runner_batches_ld_preserves_tsv_fields_and_writes_report(tmp_path, small_panel, mock_plink):
    paths = runner_paths(tmp_path, small_panel)
    source = candidates(("rs1", "rs2", "rs4", "rsMissing"),
                        domains=["inflammation", "inflammation", "pigmentation", "pigmentation"],
                        ranks=[1, 2, 1, 2])
    source["GWAS_P_VALUE"] = ["1e-999", "0.0000000100", "1e-7", ""]
    source.to_csv(paths["input_path"], sep="\t", index=False)
    result = ld_clumping.run_ld_clumping(**paths)
    assert result.LD_STATUS.tolist() == ["retained", "clumped", "retained", "missing_reference"]
    assert result.GWAS_P_VALUE.tolist() == source.GWAS_P_VALUE.tolist()
    calls = [command for command in mock_plink if "--pfile" in command]
    assert len(calls) == 1
    assert "--r2-unphased" in calls[0]
    assert calls[0][calls[0].index("--ld-window-r2") + 1] == "0"
    assert not any("--clump" in argument for command in mock_plink for argument in command)
    report = paths["report_path"].read_text()
    for expected in ("PLINK v2.0.0-test", "GRCh38", "Total input SNPs: 4",
                     "Reference-matched SNPs: 3", "Reference-missing SNPs: 1",
                     "Percentage matched: 75.00%", "Retained SNPs: 2", "Clumped SNPs: 1",
                     "Reference-ambiguous SNPs: 0",
                     "inflammation\t2\t2\t0\t0\t0\t1\t1", "pigmentation\t2\t1\t1\t0\t0\t1\t0",
                     "Input build compatibility: not established"):
        assert expected in report
    assert (paths["intermediate_dir"] / "ld.vcor").is_file()
    assert (paths["intermediate_dir"] / "command.json").is_file()
    assert not list(tmp_path.glob("*.vcor"))


def test_step_nine_uses_actual_step_eight_settings_and_reference(tmp_path, small_panel, mock_plink):
    import hashlib

    from pipeline.final_candidate_panel import run_final_candidate_panel

    paths = runner_paths(tmp_path, small_panel)
    candidates(("rs1", "rs2"), ranks=[1, 2]).to_csv(paths["input_path"], sep="\t", index=False)
    ld_clumping.run_ld_clumping(**paths, r2_threshold=0.75, window_kb=0.1)
    table = paths["output_path"]
    manifest = json.loads(ld_clumping.ld_manifest_path(table).read_text())
    assert manifest["input_sha256"] == hashlib.sha256(paths["input_path"].read_bytes()).hexdigest()
    assert manifest["ld_sample_ids"] == [["0", f"sample{i}"] for i in range(63)]
    for suffix in (".pgen", ".pvar", ".psam"):
        path = Path(f"{small_panel}{suffix}")
        assert manifest["reference_files"][suffix]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    panel = run_final_candidate_panel(
        table, tmp_path / "panel.tsv", tmp_path / "audit.tsv", tmp_path / "report.txt",
    )
    assert panel.SNP.tolist() == ["rs1"]
    assert "r2 >= 0.75, distance <= 0.1 kb" in (tmp_path / "report.txt").read_text()


def test_all_reference_missing_rows_remain_and_no_ld_call_is_made(tmp_path, small_panel, mock_plink):
    paths = runner_paths(tmp_path, small_panel)
    candidates(("rsMissing",)).to_csv(paths["input_path"], sep="\t", index=False)
    result = ld_clumping.run_ld_clumping(**paths)
    assert result.LD_STATUS.tolist() == ["missing_reference"]
    assert result.LD_R2.isna().all()
    assert result.LD_DISTANCE_BP.isna().all()
    assert not [command for command in mock_plink if "--pfile" in command]


def test_failed_ld_validation_preserves_diagnostics(tmp_path, small_panel, mock_plink, monkeypatch):
    paths = runner_paths(tmp_path, small_panel)
    candidates().to_csv(paths["input_path"], sep="\t", index=False)

    def fail_validation(*args):
        raise ValueError("Undefined LD in fixture")

    monkeypatch.setattr(ld_clumping, "read_ld_pairs", fail_validation)
    with pytest.raises(ValueError, match="Undefined LD"):
        ld_clumping.run_ld_clumping(**paths)
    failed_runs = list(paths["intermediate_dir"].glob("run_*"))
    assert len(failed_runs) == 1
    assert (failed_runs[0] / "failure.txt").read_text() == "Undefined LD in fixture\n"
    assert (failed_runs[0] / "ld.vcor").is_file()
    assert (failed_runs[0] / "ld.log").is_file()
    assert not paths["output_path"].exists()


def test_missing_plink_error_is_clear(monkeypatch):
    monkeypatch.setattr(ld_clumping.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="PLINK 2 executable not found.*Install plink2"):
        ld_clumping.run_ld_clumping(plink="missing_plink2")


def test_missing_step_seven_error_is_clear(tmp_path, small_panel, mock_plink):
    with pytest.raises(FileNotFoundError, match="Missing Step 07 input.*Run Step 07"):
        ld_clumping.run_ld_clumping(**runner_paths(tmp_path, small_panel))


@pytest.mark.parametrize("suffix", [".pgen", ".pvar", ".psam"])
def test_missing_reference_component_error_is_clear(tmp_path, small_panel, mock_plink, suffix):
    paths = runner_paths(tmp_path, small_panel)
    candidates().to_csv(paths["input_path"], sep="\t", index=False)
    Path(f"{small_panel}{suffix}").unlink()
    with pytest.raises(FileNotFoundError, match="LD reference panel file.*" + suffix[1:]):
        ld_clumping.run_ld_clumping(**paths)
    assert not paths["output_path"].exists()


@pytest.mark.parametrize("contents", [
    "SNP\tPRIMARY_DOMAIN\nrs1\tinflammation\n",
    "SNP\tPRIMARY_DOMAIN\tDOMAIN_RANK\nrs1\tinflammation\tbad\n",
    "SNP\tPRIMARY_DOMAIN\tDOMAIN_RANK\tDOMAIN_RANK\nrs1\tinflammation\t1\t1\n",
])
def test_runner_rejects_malformed_step_seven(tmp_path, small_panel, mock_plink, contents):
    paths = runner_paths(tmp_path, small_panel)
    paths["input_path"].write_text(contents)
    with pytest.raises(ValueError, match="(DOMAIN_RANK|unique)"):
        ld_clumping.run_ld_clumping(**paths)
    assert not paths["output_path"].exists()


@pytest.mark.parametrize("contents", [
    "1\t1000\trs1\tA\tG\n",
    "#CHROM\tID\tPOS\tREF\tALT\n1\trs1\t1000\tA\tG\n",
    "#CHROM\tPOS\tID\tREF\tALT\n",
    "#CHROM\tPOS\tID\tREF\tALT\n1\tzero\trs1\tA\tG\n",
    "#CHROM\tPOS\tID\tREF\tALT\n1\t0\trs1\tA\tG\n",
    "#CHROM\tPOS\tID\tREF\tALT\n1\t1000\trs1\tA\n",
    "#CHROM\tPOS\tID\tREF\tALT\n1\t1000\trs1\tA\t.\n",
])
def test_malformed_reference_pvar_is_rejected(tmp_path, contents):
    prefix = tmp_path / "broken"
    Path(f"{prefix}.pvar").write_text(contents)
    with pytest.raises(ValueError, match="Malformed reference PVAR"):
        ld_clumping.read_reference_variants(prefix, {"rs1"})


@pytest.mark.parametrize("duplicate", [
    "1\t1000\trs1\tA\tT\n",  # Different allele at the same position.
    "1\t2000\trs1\tA\tG\n",  # Same alleles at a different position.
    "1\t1000\trs1\tA\tG\n",  # Even identical records need genotype disambiguation.
])
def test_reference_duplicate_candidates_are_unresolved_but_unrelated_duplicates_are_harmless(
    tmp_path, duplicate
):
    prefix = tmp_path / "tiny"
    pvar = Path(f"{prefix}.pvar")
    header = "#CHROM\tPOS\tID\tREF\tALT\n"
    pvar.write_text(header + "1\t1000\trs1\tA\tG\n" + duplicate + "2\t3000\trs1\tC\tT\n"
                    + "1\t4000\trs2\tA\tG\n")
    matched, metadata = ld_clumping.read_reference_variants(prefix, {"rs1", "rs2"})
    assert matched == {"rs2": ReferenceVariant("1", 4000, "A", "G")}
    records = metadata["ambiguous_candidates"]["rs1"]
    assert len(records) == 3
    assert records[0] == {"chrom": "1", "position": 1000, "ref": "A", "alt": "G"}
    assert records[-1] == {"chrom": "2", "position": 3000, "ref": "C", "alt": "T"}
    pvar.write_text(header + "1\t1000\trs1\tA\tG\n1\t2000\t.\tA\tG\n1\t3000\t.\tA\tG\n")
    matched, metadata = ld_clumping.read_reference_variants(prefix, {"rs1", "rsMissing"})
    assert matched == {"rs1": ReferenceVariant("1", 1000, "A", "G")}
    assert metadata["variant_records"] == 3
    assert metadata["ambiguous_candidates"] == {}
    assert "not independently established" in metadata["build_evidence"]


@pytest.mark.parametrize("ids", [("rs1", "rs2", "rs3", "rsMissing"), ("rs1",)])
def test_runner_preserves_ambiguous_rows_and_excludes_them_from_plink(tmp_path, small_panel, mock_plink, ids):
    paths = runner_paths(tmp_path, small_panel)
    with Path(f"{small_panel}.pvar").open("a") as handle:
        handle.write("1\t1000\trs1\tA\tT\n")
    source = candidates(ids)
    source.to_csv(paths["input_path"], sep="\t", index=False)
    result = ld_clumping.run_ld_clumping(**paths)
    by_id = result.set_index("SNP")
    ambiguous = by_id.loc["rs1"]
    assert ambiguous.LD_STATUS == "ambiguous_reference"
    assert not ambiguous.LD_REFERENCE_MATCH
    assert pd.isna(ambiguous.LD_INDEX_SNP)
    assert pd.isna(ambiguous.LD_R2)
    assert pd.isna(ambiguous.LD_DISTANCE_BP)
    assert_frame_equal(result[source.columns], source.astype(str), check_dtype=False)
    extracted = (paths["intermediate_dir"] / "candidates.txt").read_text().splitlines()
    assert "rs1" not in extracted
    manifest = json.loads((paths["intermediate_dir"] / "command.json").read_text())
    assert len(manifest["ambiguous_reference_candidates"]["rs1"]) == 2
    report = paths["report_path"].read_text()
    assert "Reference-ambiguous SNPs: 1" in report
    assert "Ambiguous reference IDs: rs1" in report
    counts = ld_clumping._counts(result)
    assert counts["input"] == counts["matched"] + counts["missing"] + counts["ambiguous"]
    assert counts["matched"] == counts["retained"] + counts["clumped"] + counts["unevaluable"]
    if len(ids) == 1:
        assert not [command for command in mock_plink if "--pfile" in command]
        assert counts["missing"] == 0
    else:
        assert by_id.loc["rs2", "LD_STATUS"] == "retained"
        assert by_id.loc["rs3", "LD_STATUS"] == "clumped"
        assert by_id.loc["rsMissing", "LD_STATUS"] == "missing_reference"
    first_output, first_report = paths["output_path"].read_bytes(), paths["report_path"].read_bytes()
    ld_clumping.run_ld_clumping(**paths)
    assert paths["output_path"].read_bytes() == first_output
    assert paths["report_path"].read_bytes() == first_report


@pytest.mark.parametrize("ref,alt,total,reason", [
    ("126", "0", "126", "monomorphic_in_founders"),
    ("0", "126", "126", "monomorphic_in_founders"),
    ("0", "0", "0", "no_observed_founder_alleles"),
    ("125", "1", "126", None),
    ("125.999999", "0.000001", "126", None),
])
def test_founder_allele_counts_identify_unevaluable_variants_without_frequency_rounding(
    tmp_path, ref, alt, total, reason
):
    path = tmp_path / "ld.acount"
    path.write_text("#CHROM\tID\tREF\tALT\tREF_CT\tALT_CTS\tOBS_CT\n"
                    + f"1\trs1\tA\tG\t{ref}\t{alt}\t{total}\n")
    assert ld_clumping.read_unevaluable_variants(path, reference(("rs1",))) == (
        {"rs1": reason} if reason else {}
    )


@pytest.mark.parametrize("ref,alt,reason", [
    ("0", "0,126", "monomorphic_in_founders"),
    ("0", "63,63", None),
    ("63", "0,63", None),
])
def test_multiallelic_founder_counts_consider_every_allele(tmp_path, ref, alt, reason):
    path = tmp_path / "ld.acount"
    path.write_text("#CHROM\tID\tREF\tALT\tREF_CT\tALT_CTS\tOBS_CT\n"
                    + f"1\trs1\tA\tG,T\t{ref}\t{alt}\t126\n")
    assert ld_clumping.read_unevaluable_variants(path, {"rs1": ReferenceVariant("1", 1000, "A", "G,T")}) == (
        {"rs1": reason} if reason else {}
    )


@pytest.mark.parametrize("row", [
    "1\trs1\tA\tG\tNaN\t0\t126\n",
    "1\trs1\tA\tG\t-1\t127\t126\n",
    "1\trs1\tA\tG\t63\t62\t126\n",
    "1\trs1\tA\tG\t63\t31,32\t126\n",
    "1\trs1\tA\tT\t63\t63\t126\n",
    "1\trsOther\tA\tG\t63\t63\t126\n",
    "1\trs1\tA\tG\t63\t63\t126\n" * 2,
    "",
])
def test_bad_founder_allele_counts_remain_errors(tmp_path, row):
    path = tmp_path / "ld.acount"
    path.write_text("#CHROM\tID\tREF\tALT\tREF_CT\tALT_CTS\tOBS_CT\n" + row)
    with pytest.raises(ValueError, match="(Malformed|disagree)"):
        ld_clumping.read_unevaluable_variants(path, reference(("rs1",)))


@pytest.mark.parametrize("metadata", ["##reference=GRCh37", "##reference=hg19",
                                      "##contig=<ID=1,length=249250621>"])
def test_incompatible_reference_build_is_rejected(tmp_path, metadata):
    prefix = tmp_path / "wrong_build"
    Path(f"{prefix}.pvar").write_text(metadata + "\n#CHROM\tPOS\tID\tREF\tALT\n1\t1000\trs1\tA\tG\n")
    with pytest.raises(ValueError, match="Reference build mismatch"):
        ld_clumping.read_reference_variants(prefix, {"rs1"})


@pytest.mark.parametrize("contents", ["#FID\tSEX\nfamily\t1\n", "#IID\tSEX\n",
                                      "#IID\tSEX\nsample\n", "#IID\tSEX\nsample\t1\nsample\t2\n"])
def test_malformed_reference_psam_is_rejected(small_panel, contents):
    Path(f"{small_panel}.psam").write_text(contents)
    with pytest.raises(ValueError, match="Malformed reference PSAM"):
        ld_clumping.validate_reference_files(small_panel)


@pytest.mark.parametrize("data,expected_error", [
    ("", "omitted"),
    ("1\t1000\trs1\t1\t1100\trs2\tnan\n", "Undefined/invalid LD"),
    ("1\t1000\trs1\t1\t1100\trs2\t1.1\n", "Undefined/invalid LD"),
    ("1\t1000\trs1\t1\t1100\trs2\tbad\n", "Malformed PLINK"),
    ("1\t1000\trs1\t1\t1200\trs2\t0.9\n", "coordinates disagree"),
    ("1\t1000\trs1\t1\t1100\trsUnknown\t0.9\n", "unexpected SNP pair"),
    ("1\t1000\trs1\t1\t1100\trs2\t0.9\n1\t1100\trs2\t1\t1000\trs1\t0.9\n", "Duplicate LD pair"),
])
def test_missing_or_invalid_ld_pairs_never_imply_independence(tmp_path, data, expected_error):
    report = tmp_path / "ld.vcor"
    report.write_text("#CHROM_A\tPOS_A\tID_A\tCHROM_B\tPOS_B\tID_B\tUNPHASED_R2\n" + data)
    with pytest.raises(ValueError, match=expected_error):
        ld_clumping.read_ld_pairs(report, reference(), {("rs1", "rs2")})


@pytest.mark.skipif(shutil.which("plink2") is None, reason="Optional tiny-fixture PLINK 2 integration")
def test_real_plink_on_tiny_reference_preserves_biological_selection(tmp_path):
    """Exercise actual VCF -> PGEN -> LD, without the production reference.

    Sixty-three synthetic unrelated samples avoid PLINK's small-founder guard.
    rs1/rs2/rs4 have identical genotypes; rs3 has zero correlation with them.
    """
    ids = ["rs1", "rs2", "rs3", "rs4", "rsDuplicate", "rsDuplicate",
           "rsMonomorphic", "rsFixedAlt", "rsNoCalls"]
    genotype = ["0/0", "0/1", "1/1", "./."]
    dosage_a = [0, 1, 2] * 21
    dosage_b = ([0] * 3 + [1] * 3 + [2] * 3) * 7
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=248956422>",
             "##reference=GRCh38", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                       + [f"sample{i}" for i in range(63)])]
    dosages_by_variant = [dosage_a, dosage_a, dosage_b, dosage_a, dosage_a, dosage_b,
                          [0] * 63, [2] * 63, [3] * 63]
    for index, (snp, dosages) in enumerate(zip(ids, dosages_by_variant)):
        lines.append("\t".join(["1", str(1000 + index * 100), snp, "A", "G", ".", "PASS", ".", "GT"]
                               + [genotype[value] for value in dosages]))
    vcf = tmp_path / "tiny.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    prefix = tmp_path / "tiny"
    executable = shutil.which("plink2")
    subprocess.run([executable, "--vcf", str(vcf), "--make-pgen", "--out", str(prefix)],
                   check=True, capture_output=True, text=True)
    source = candidates(ids[:4] + ["rsDuplicate", "rsMissing"] + ids[6:],
                        domains=["inflammation"] * 3 + ["pigmentation"] * 6,
                        ranks=[1, 2, 3, 1, 2, 3, 4, 5, 6])
    input_path = tmp_path / "07.tsv"
    output_path = tmp_path / "08.tsv"
    report_path = tmp_path / "08_report.txt"
    source.to_csv(input_path, sep="\t", index=False)
    kwargs = dict(input_path=input_path, output_path=output_path, report_path=report_path,
                  reference_prefix=prefix, plink=executable, r2_threshold=0.2, window_kb=500,
                  intermediate_dir=tmp_path / "intermediate")
    result = ld_clumping.run_ld_clumping(**kwargs)
    by_id = result.set_index("SNP")
    assert by_id.LD_STATUS.to_dict() == {
        "rs1": "retained", "rs2": "clumped", "rs3": "retained",
        "rs4": "retained", "rsDuplicate": "ambiguous_reference", "rsMissing": "missing_reference",
        "rsMonomorphic": "unevaluable_reference", "rsFixedAlt": "unevaluable_reference",
        "rsNoCalls": "unevaluable_reference",
    }
    assert by_id.loc["rs2", "LD_INDEX_SNP"] == "rs1"
    assert by_id.loc["rs2", "LD_R2"] == pytest.approx(1.0)
    assert by_id.loc["rs2", "LD_DISTANCE_BP"] == 100
    for snp in ids[6:]:
        assert by_id.loc[snp, "LD_REFERENCE_MATCH"]
        assert pd.isna(by_id.loc[snp, "LD_INDEX_SNP"])
        assert pd.isna(by_id.loc[snp, "LD_R2"])
    manifest = json.loads((tmp_path / "intermediate" / "command.json").read_text())
    assert manifest["unevaluable_reference_candidates"] == {
        "rsMonomorphic": "monomorphic_in_founders", "rsFixedAlt": "monomorphic_in_founders",
        "rsNoCalls": "no_observed_founder_alleles",
    }
    assert_frame_equal(result[source.columns].sort_values("SNP").reset_index(drop=True),
                       pd.read_csv(input_path, sep="\t", dtype=str).sort_values("SNP").reset_index(drop=True),
                       check_dtype=False)
    first_output, first_report = output_path.read_bytes(), report_path.read_bytes()
    repeated = ld_clumping.run_ld_clumping(**kwargs)
    assert_frame_equal(result, repeated)
    assert output_path.read_bytes() == first_output
    assert report_path.read_bytes() == first_report
    assert "PLINK" in report_path.read_text()
