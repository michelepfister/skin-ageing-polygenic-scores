import json
import subprocess
import sys
from pathlib import Path

import pytest

from pipeline import paired_scores
from pipeline.paired_scores import run_paired_scores
from pipeline.score_eligibility import run_score_eligibility
from pipeline.score_standardization import run_score_standardization
from tests.test_score_eligibility import make_effects, make_reference, read_tsv


def make_checkpoint(folder, with_fid=True, analyses=("A", "B", "C"), betas=None, evidence=None):
    reference = make_reference(folder)
    candidates = make_effects(folder, betas={"rs4": "-0.4"} if betas is None else betas, evidence=evidence)
    fids = ("f", "f", "g", "f", "h", "i")
    if not with_fid:
        psam = reference.with_suffix(".psam")
        lines = psam.read_text().splitlines()
        psam.write_text("#" + "\n".join(line.split("\t", 1)[1] for line in lines) + "\n")

    def write_samples(name, ids):
        rows = [f"{fid}\t{iid}" if with_fid else iid for fid, iid in zip(fids, ids)]
        header = "FID\tIID" if with_fid else "IID"
        (folder / name).write_text("\n".join([header, *rows]) + "\n")

    write_samples("I.tsv", "ABCDEF")
    write_samples("R.tsv", "ABCD")  # Includes the nonfounder D and excludes E and F.
    settings = folder / "eligibility.json"
    settings.write_text(json.dumps({
        "reference_prefix": reference.name, "scoring_samples": "I.tsv", "reference_samples": "R.tsv",
        "sample_call_rate": 0, "variant_call_rate": 0.5, "ld_window_kb": 0.5,
    }))
    checkpoint = folder / "eligibility"
    run_score_eligibility(candidates, [folder / analysis for analysis in analyses], checkpoint, settings)
    return checkpoint, reference


@pytest.mark.parametrize("with_fid", [True, False])
def test_real_plink_scores_match_hand_calculation(tmp_path, with_fid):
    checkpoint, _ = make_checkpoint(tmp_path, with_fid)
    panel = tmp_path / "09_final_candidate_panel.tsv"
    panel.write_text("SNP\nrs1\n")
    originals = {path: path.read_bytes() for path in checkpoint.rglob("*") if path.is_file()}
    originals[panel] = panel.read_bytes()
    output = tmp_path / "scores"
    repo = Path(__file__).resolve().parents[1]
    process = subprocess.run([
        sys.executable, str(repo / "run_pipeline.py"), "--start-from", "12", "--stop-after", "12",
        "--eligibility-input", str(checkpoint), "--scores-output", str(output),
    ], capture_output=True, text=True)
    assert process.returncode == 0, process.stderr

    rows = read_tsv(output / "individual_scores.tsv")
    summary = read_tsv(output / "model_summary.tsv")
    meta = json.loads((output / "manifest.json").read_text())
    assert meta["status"] == "raw_scores_complete"
    assert meta["individual_score_rows"] == len(rows) == 24
    assert (meta["scoring_count"], meta["reference_count"]) == (6, 4)
    assert len(meta["plink_commands"]) == 1 + meta["model_count"] == 5
    assert all("--score-col-nums" in command for command in meta["plink_commands"][1:])
    assert all(row["scoring_status"] == "skipped_empty" for row in summary if row["analysis_id"] == "C")
    assert any(row["status"] == "single_snp_limited_comparison" and row["scoring_status"] == "scored"
               for row in summary)

    pigmentation = {row["IID"]: row for row in rows
                    if row["analysis_id"] == "A" and row["primary_domain"] == "pigmentation"}
    # Weights for rs2 (ALT), rs4 (REF), rs6 (ALT) are +0.2, -0.4, +0.2.
    # A,B,C have 0,1,2 ALT copies at each. D has usable ALT dosages 0.375
    # at rs2 and rs4, despite missing hardcalls, and gets 1 imputed ALT at rs6.
    # F is fully imputed from A,B,C,D: ALT dosages 0.84375, 0.84375, 1.
    expected = {
        "A": (-0.8, -2, 0), "B": (0, 1, 0), "C": (0.8, 4, 0),
        "D": (-0.375, -0.25, 1), "E": (0.8, 4, 0), "F": (-0.09375, 0.6875, 3),
    }
    assert set(pigmentation) == expected.keys()
    for iid, (weighted, equal, imputed) in expected.items():
        row = pigmentation[iid]
        assert float(row["weighted_raw"]) == pytest.approx(weighted)
        assert float(row["equal_raw"]) == pytest.approx(equal)
        assert int(row["imputed_loci"]) == imputed
        assert int(row["observed_loci"]) == 3 - imputed
        assert int(row["eligible_loci"]) == 3
    assert pigmentation["D"]["coverage_status"] == "partially_imputed"
    assert pigmentation["F"]["coverage_status"] == "fully_imputed"
    assert [pigmentation[iid]["FID"] for iid in "ABCDEF"] == list("ffgfhi" if with_fid else "000000")
    model_dir = output / "models" / pigmentation["A"]["model_id"]
    assert (model_dir / "plink.sscore.vars").read_text().splitlines() == ["rs2", "rs4", "rs6"]
    assert {row["ID"] for row in read_tsv(model_dir / "reference_frequencies.afreq")} == {"rs2", "rs4", "rs6"}
    assert all(path.read_bytes() == content for path, content in originals.items())

    with pytest.raises(FileExistsError):
        run_paired_scores(checkpoint, output)
    with pytest.raises(ValueError, match="outside"):
        run_paired_scores(checkpoint, checkpoint / "scores")


@pytest.mark.parametrize("uniform", [False, True])
def test_biological_scores_with_frozen_dosages(tmp_path, uniform):
    def evidence(snp):
        support = uniform or snp == "rs4"
        return {
            "GENE(S)": "SUPPORTED" if support else "UNMEASURED",
            "EQTL_SCORE": "0", "EQTL_SOURCE_STATUS": "missing files: skin",
            "PQTL_SCORE": "1" if support else "0", "PQTL_SOURCE_STATUS": "scanned available files: file",
            "SKIN_EXPRESSION_SCORE": "1" if support else "0",
        }

    checkpoint, _ = make_checkpoint(tmp_path, analyses=("A",), evidence=evidence)
    candidates = tmp_path / "07_domain_normalized_ranked_snps.tsv"
    expression = tmp_path / "expression.tsv"
    expression.write_text("GENE\tSKIN_EXPRESSION_SCORE\nSUPPORTED\t1\n")
    output = tmp_path / "scores"
    run_paired_scores(checkpoint, output, (candidates, expression))
    rows = [r for r in read_tsv(output / "individual_scores.tsv") if r["primary_domain"] == "pigmentation"]
    by_id = {r["IID"]: r for r in rows}
    expected = {"A": -0.96, "B": -0.08, "C": 0.8, "D": -0.505, "E": 0.8, "F": -0.18625}
    for sample, row in by_id.items():
        value = 1.2 * float(row["weighted_raw"]) if uniform else expected[sample]
        assert float(row["biological_raw"]) == pytest.approx(value)
    assert by_id["D"]["imputed_loci"] == "1"
    table = output / "models" / by_id["D"]["model_id"] / "weights.tsv"
    weights = {r["ID"]: r for r in read_tsv(table)}
    assert weights["rs4"]["EQTL_SUPPORT"] == "unavailable"
    assert weights["rs4"]["BIOLOGICAL_MULTIPLIER"] == "1.2"
    assert float(weights["rs4"]["BIOLOGICAL_WEIGHT"]) == pytest.approx(-0.48)
    if not uniform:
        assert weights["rs6"]["SKIN_EXPRESSION_SUPPORT"] == "unavailable"
        assert weights["rs6"]["BIOLOGICAL_MULTIPLIER"] == "1.0"

    standardized = tmp_path / "standardized"
    run_score_standardization(output, standardized)
    scores = [r for r in read_tsv(standardized / "individual_scores.tsv")
              if r["primary_domain"] == "pigmentation"]
    assert len(scores) == len(rows)
    if uniform:
        assert all(r["biological_z"] == r["weighted_z"] for r in scores)
    else:
        ref = [float(r["biological_z"]) for r in scores if r["IID"] in "ABCD"]
        assert sum(ref) == pytest.approx(0, abs=1e-12)
        assert sum(value ** 2 for value in ref) / len(ref) == pytest.approx(1)


@pytest.mark.parametrize("increment", [0.0, 0.5])
def test_biological_increment_scales_supported_layers(tmp_path, increment):
    def evidence(snp):
        return {
            "GENE(S)": "SUPPORTED", "EQTL_SCORE": "0", "EQTL_SOURCE_STATUS": "missing files: skin",
            "PQTL_SCORE": "1", "PQTL_SOURCE_STATUS": "scanned available files: file",
            "SKIN_EXPRESSION_SCORE": "1",
        }

    checkpoint, _ = make_checkpoint(tmp_path, analyses=("A",), evidence=evidence)
    expression = tmp_path / "expression.tsv"
    expression.write_text("GENE\tSKIN_EXPRESSION_SCORE\nSUPPORTED\t1\n")
    output = tmp_path / "scores"
    evidence_paths = (tmp_path / "07_domain_normalized_ranked_snps.tsv", expression)
    metadata = run_paired_scores(checkpoint, output, evidence_paths, biological_increment=increment)
    assert metadata["biological"]["increment"] == increment
    for row in read_tsv(output / "individual_scores.tsv"):
        assert float(row["biological_raw"]) == pytest.approx((1 + 2 * increment) * float(row["weighted_raw"]))
    with pytest.raises(ValueError, match="non-negative"):
        run_paired_scores(checkpoint, tmp_path / "negative", evidence_paths, biological_increment=-0.1)


def test_tampered_checkpoint_and_reference_rejected(tmp_path):
    checkpoint, reference = make_checkpoint(tmp_path)
    frequencies = checkpoint / "reference_frequencies.afreq"
    original = frequencies.read_bytes()
    frequencies.write_bytes(original + b"\n")
    output = tmp_path / "scores"
    with pytest.raises(ValueError, match="file fingerprint"):
        run_paired_scores(checkpoint, output)
    assert not output.exists()

    frequencies.write_bytes(original)
    pvar = reference.with_suffix(".pvar")
    pvar.write_bytes(pvar.read_bytes().replace(b"rs4\tG\tA", b"rs4\tG\tC"))
    with pytest.raises(ValueError, match="allele mismatch for rs4"):
        run_paired_scores(checkpoint, output)
    assert not output.exists()


def test_plink_omission_rejects_the_pair(tmp_path, monkeypatch):
    checkpoint, _ = make_checkpoint(tmp_path)
    run_plink = paired_scores._run_plink

    def omit_variant(command, cwd=None):
        result = run_plink(command, cwd)
        if "--score" in command:
            used = cwd / (command[-1] + ".sscore.vars")
            used.write_text("")
        return result

    monkeypatch.setattr(paired_scores, "_run_plink", omit_variant)
    output = tmp_path / "scores"
    with pytest.raises(ValueError, match="different set of SNPs"):
        run_paired_scores(checkpoint, output)
    assert json.loads((output / "manifest.json").read_text())["status"] == "scoring_failed"
    assert not (output / "individual_scores.tsv").exists()
    assert not list(output.rglob("*.sscore"))
    assert list(output.rglob("plink.log"))


def test_empty_checkpoint_records_skipped_models(tmp_path):
    checkpoint, _ = make_checkpoint(tmp_path, analyses=("C",))
    output = tmp_path / "scores"
    meta = run_paired_scores(checkpoint, output)
    assert meta["status"] == "no_eligible_models"
    assert meta["step11_status"] == "empty_qc_pool"
    assert meta["plink_commands"] == []
    summary = read_tsv(output / "model_summary.tsv")
    assert summary and all(row["scoring_status"] == "skipped_empty" for row in summary)
    assert not (output / "individual_scores.tsv").exists()
