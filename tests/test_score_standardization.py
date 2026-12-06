import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, pstdev

import pytest

import run_pipeline
from pipeline.paired_scores import run_paired_scores
from pipeline.score_standardization import (
    _compare_scores,
    _parameters,
    apply_frozen_calibration,
    run_score_standardization,
)
from tests.test_paired_scores import make_checkpoint
from tests.test_score_eligibility import read_tsv


def test_step_13_calibrates_and_plots_real_plink_fixture(tmp_path):
    eligibility, _ = make_checkpoint(tmp_path)
    scores, output = tmp_path / "scores", tmp_path / "phase_e"
    run_paired_scores(eligibility, scores)
    panel = tmp_path / "09_final_candidate_panel.tsv"
    panel.write_text("SNP\nrs1\n")
    originals = {path: path.read_bytes() for root in (eligibility, scores)
                 for path in root.rglob("*") if path.is_file()}
    originals[panel] = panel.read_bytes()

    repo = Path(__file__).resolve().parents[1]
    result = subprocess.run([
        sys.executable, str(repo / "run_pipeline.py"), "--start-from", "13", "--stop-after", "13",
        "--scores-input", str(scores), "--standardization-output", str(output),
    ], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["status"] == "standardization_complete"
    model_count = len(read_tsv(eligibility / "model_summary.tsv"))
    assert manifest["model_status_counts"] == {"skipped_empty": model_count - 4, "standardized": 4}
    models = json.loads((output / "standardization.json").read_text())["models"]
    rows = read_tsv(output / "individual_scores.tsv")
    assert len(rows) == 24
    subset = sorted(
        (row for row in rows if (row["analysis_id"], row["primary_domain"]) == ("A", "pigmentation")),
        key=lambda row: row["IID"],
    )
    model = models[subset[0]["model_id"]]
    assert model["reference_count"] == 4
    assert model["ddof"] == 0
    for method, raw_values in (("weighted", [-0.8, 0, 0.8, -0.375, 0.8, -0.09375]),
                               ("equal", [-2, 1, 4, -0.25, 4, 0.6875])):
        mu, sd = mean(raw_values[:4]), pstdev(raw_values[:4])
        assert model["parameters"][method] == pytest.approx({"mean": mu, "sd": sd})
        assert [float(row[f"{method}_z"]) for row in subset] == pytest.approx([
            (value - mu) / sd for value in raw_values
        ])
        assert mean(float(row[f"{method}_z"]) for row in subset[:4]) == pytest.approx(0, abs=1e-12)
        assert pstdev(float(row[f"{method}_z"]) for row in subset[:4]) == pytest.approx(1)
    assert {locus["SNP"]: locus["gbar"] for locus in model["loci"]} == pytest.approx(
        {"rs2": 0.84375, "rs4": 1.15625, "rs6": 1.0}
    )
    assert subset[2]["weighted_rank"] == subset[4]["weighted_rank"] == "1.5"
    assert subset[-1]["coverage_status"] == "fully_imputed"

    metrics = read_tsv(output / "sensitivity.tsv")
    for row in metrics:
        if row["status"] == "single_snp_limited_comparison":
            assert float(row["max_absolute_delta_z"]) == pytest.approx(0, abs=1e-6)
            assert float(row["spearman"]) == pytest.approx(1)
    metric = next(row for row in metrics if row["model_id"] == subset[0]["model_id"])
    assert 0 < float(metric["pearson"]) < 1
    assert float(metric["spearman"]) == pytest.approx(1)
    assert metric["fully_imputed_count"] == "1"
    contributions = defaultdict(list)
    for row in read_tsv(output / "locus_contributions.tsv"):
        contributions[row["model_id"], row["IID"]].append(float(row["delta_z_contribution"]))
    for row in rows:
        terms = contributions[row["model_id"], row["IID"]]
        assert len(terms) == int(row["eligible_loci"])
        assert abs(math.fsum(terms) - float(row["delta_z"])) < 1e-6
        assert [abs(term) for term in terms] == sorted(map(abs, terms), reverse=True)

    audit = read_tsv(eligibility / "eligibility_audit.tsv")
    for counts in read_tsv(output / "snp_selection_counts.tsv"):
        candidates = [row for row in audit if all(
            row[name] == counts[name] for name in ("analysis_id", "primary_domain")
        )]
        assert tuple(int(counts[name]) for name in ("candidates", "verified", "qc_passing", "retained")) == (
            len(candidates), sum(int(row["verified"]) for row in candidates),
            sum(int(row["qc_pass"]) for row in candidates),
            sum(row["reason"] == "retained" for row in candidates),
        )
    assert len(manifest["figures"]) == 7
    for figure in manifest["figures"]:
        assert (output / figure["file"]).read_bytes().startswith(b"%PDF")
        if figure["kind"] == "paired_scores":
            plotted = [row for row in rows if row["model_id"] == figure["model_id"]]
            assert figure["sample_count"] == len(plotted)
            assert figure["fully_imputed_count"] == sum(row["coverage_status"] == "fully_imputed"
                                                       for row in plotted)
    assert all(path.read_bytes() == data for path, data in originals.items())
    with pytest.raises(FileExistsError):
        run_score_standardization(scores, output)

    missing_calls = {(locus["variant_key"], locus["counted_allele"]): None for locus in model["loci"]}
    later_called = {key: 2 for key in missing_calls}
    assert apply_frozen_calibration(model, missing_calls)["weighted_z"] == pytest.approx(0, abs=1e-6)
    alone = apply_frozen_calibration(model, later_called)
    assert alone == [apply_frozen_calibration(model, calls) for calls in (missing_calls, later_called)][1]
    with pytest.raises(ValueError, match="Missing required loci"):
        apply_frozen_calibration(model, {})
    with pytest.raises(ValueError, match="fingerprint"):
        apply_frozen_calibration({**model, "ddof": 1}, later_called)


def test_constant_equal_score_omits_pair_but_keeps_eligibility_figure(tmp_path):
    eligibility, _ = make_checkpoint(tmp_path, analyses=("A",), betas={"rs4": "0.4", "rs6": "0"})
    scores, output = tmp_path / "scores", tmp_path / "phase_e"
    run_paired_scores(eligibility, scores)
    result = run_score_standardization(scores, output)
    assert result["status"] == "standardization_partial"
    rows = read_tsv(output / "sensitivity.tsv")
    constant = next(row for row in rows if row["primary_domain"] == "pigmentation")
    assert constant["standardization_status"] == "zero_or_nonfinite_reference_sd"
    assert constant["retained"] == "2"
    assert constant["pearson"] == constant["spearman"] == ""
    assert constant["correlation_status"] == "undefined_reference_sd"
    assert len(result["figures"]) == 2
    assert all(row["primary_domain"] != "pigmentation" for row in read_tsv(output / "individual_scores.tsv"))


def test_empty_models_still_produce_selection_figure(tmp_path):
    eligibility, _ = make_checkpoint(tmp_path, analyses=("C",))
    scores, output = tmp_path / "scores", tmp_path / "phase_e"
    run_paired_scores(eligibility, scores)
    result = run_score_standardization(scores, output)
    assert result["status"] == "no_standardized_models"
    assert [figure["kind"] for figure in result["figures"]] == ["snp_selection"]
    assert all(row["retained"] == "0" for row in read_tsv(output / "snp_selection_counts.tsv"))
    assert read_tsv(output / "individual_scores.tsv") == []


def test_rejects_modified_checkpoints(tmp_path):
    eligibility, _ = make_checkpoint(tmp_path)
    scores, output = tmp_path / "scores", tmp_path / "phase_e"
    run_paired_scores(eligibility, scores)
    raw = scores / "individual_scores.tsv"
    original = raw.read_bytes()
    raw.write_bytes(original + b"\n")
    with pytest.raises(ValueError, match="file fingerprint"):
        run_score_standardization(scores, output)
    raw.write_bytes(original)
    audit = eligibility / "eligibility_audit.tsv"
    audit.write_bytes(audit.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="file fingerprint"):
        run_score_standardization(scores, output)
    assert not output.exists()


def test_allele_reversal_and_tiny_weight_scaling_preserve_z_and_contributions():
    samples = {("0", iid) for iid in "ABC"}

    def score(scale, swapped):
        reference_dosages = [(0, 2), (1, 0), (2, 1)]
        weighted, equal = (0.2 * scale, -0.4 * scale), (1, -1)
        if swapped:
            reference_dosages = [(2 - left, right) for left, right in reference_dosages]
            weighted, equal = (-weighted[0], weighted[1]), (-equal[0], equal[1])
        dosages = dict(zip(sorted(samples), reference_dosages))
        loci = [{"SNP": snp, "weighted_weight": w, "equal_weight": u, "gbar": 1}
                for snp, w, u in zip(("rs1", "rs2"), weighted, equal)]
        rows = [{"FID": fid, "IID": iid,
                 "weighted_raw": math.fsum(w * x for w, x in zip(weighted, d)),
                 "equal_raw": math.fsum(u * x for u, x in zip(equal, d))}
                for (fid, iid), d in dosages.items()]
        status, _, terms = _compare_scores(rows, _parameters(rows, samples), samples, loci, dosages)
        assert status == "standardized"
        return rows, [row["delta_z_contribution"] for row in sorted(
            terms, key=lambda row: (row["IID"], row["SNP"])
        )]

    original, terms = score(1, False)
    for scale, swapped in ((1e-25, False), (1, True)):
        updated, updated_terms = score(scale, swapped)
        for field in ("weighted_z", "equal_z"):
            assert [row[field] for row in updated] == pytest.approx([row[field] for row in original])
        assert updated_terms == pytest.approx(terms)


def test_step_13_runner_validates_and_chains_steps_12_and_13(tmp_path, monkeypatch):
    scores, eligibility, output = (tmp_path / name for name in ("scores", "eligibility", "output"))
    with pytest.raises(ValueError, match="--standardization-output"):
        run_pipeline.run(13, 13, scores_input=scores)
    with pytest.raises(ValueError, match="--scores-input"):
        run_pipeline.run(13, 13, standardization_output=output)
    with pytest.raises(ValueError, match="non-nested"):
        run_pipeline.run(13, 13, scores_input=scores, standardization_output=scores / "report")

    calls = []
    monkeypatch.setattr(run_pipeline, "run_paired_scores",
                        lambda *args: calls.append(args) or {"status": "raw_scores_complete"})
    monkeypatch.setattr(run_pipeline, "run_score_standardization",
                        lambda *args: calls.append(args) or {"status": "standardization_complete"})
    run_pipeline.run(12, 13, eligibility_input=eligibility, scores_output=scores,
                     standardization_output=output)
    assert calls == [(eligibility, scores), (scores, output, eligibility)]
