import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import run_pipeline as pipeline_runner
from pipeline import config
from run_pipeline import run
from tests.test_snp_priority_score import _evidence_tables


def test_steps_six_seven_write_reproducible_combined_tables(tmp_path, monkeypatch):
    qtl, skin, literature, pathway = _evidence_tables()
    qtl["PRIMARY_DOMAIN"] = ["inflammation"] * 3 + ["oxidative_stress"] * 2
    qtl["GWAS_P_VALUE"] = "1e-450"
    qtl["SOURCE_NOTE"] = "NA"
    for step in range(2, 8):
        monkeypatch.setattr(config, f"STEP{step}_OUTPUT", tmp_path / f"{step}.tsv")
    for step, frame in [(2, skin), (3, qtl), (4, literature), (5, pathway)]:
        frame.to_csv(getattr(config, f"STEP{step}_OUTPUT"), sep="\t", index=False)
    run(start_from=6, stop_after=7)
    first = [config.STEP6_OUTPUT.read_bytes(), config.STEP7_OUTPUT.read_bytes()]
    result = pd.read_csv(config.STEP7_OUTPUT, sep="\t", dtype=str, keep_default_na=False)
    assert len(result) == len(qtl) == result.SNP.nunique()
    source = pd.read_csv(config.STEP3_OUTPUT, sep="\t", dtype=str, keep_default_na=False)
    assert_frame_equal(result[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    run(start_from=6, stop_after=7)
    assert first == [config.STEP6_OUTPUT.read_bytes(), config.STEP7_OUTPUT.read_bytes()]


@pytest.mark.parametrize("kwargs,expected", [
    ({"start_from": 8, "stop_after": 8}, ["ld"]),
    ({"start_from": 8}, ["ld", "panel"]),
    ({"start_from": 9}, ["panel"]),
    ({"start_from": 9, "stop_after": 9}, ["panel"]),
])
def test_final_steps_are_integrated_and_step_nine_is_default_final_step(monkeypatch, kwargs, expected):
    calls = []
    monkeypatch.setattr(pipeline_runner, "run_ld_clumping", lambda: calls.append("ld"))
    monkeypatch.setattr(pipeline_runner, "run_final_candidate_panel", lambda: calls.append("panel"))
    pipeline_runner.run(**kwargs)
    assert calls == expected
    assert 10 in pipeline_runner.STEPS


def test_runner_propagates_no_cache_to_step_five(tmp_path, monkeypatch):
    input_path, output_path = tmp_path / "1.tsv", tmp_path / "5.tsv"
    input_path.write_text("SNP\tGENE(S)\nrs1\tGSR\n")
    monkeypatch.setattr(config, "STEP1_OUTPUT", input_path)
    monkeypatch.setattr(config, "STEP5_OUTPUT", output_path)

    def pathway_evidence(snps, use_cache):
        assert use_cache is False
        return snps

    monkeypatch.setattr(pipeline_runner, "score_pathway_evidence", pathway_evidence)
    run(start_from=5, stop_after=5, use_cache=False)
    assert output_path.read_bytes() == input_path.read_bytes()


def test_step_ten_supports_coverage_audit_and_configured_curation(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="--effects-output"):
        run(start_from=10, stop_after=10)
    calls = []
    monkeypatch.setattr(
        pipeline_runner, "run_gwas_effects",
        lambda *args: calls.append(args) or {"status": "effects_curated"},
    )
    settings, output = tmp_path / "settings.json", tmp_path / "effects"
    run(start_from=10, stop_after=10, effects_output=output)
    with pytest.raises(ValueError, match="Step 10 cannot find a settings file"):
        run(start_from=10, stop_after=10, score_config=settings, effects_output=output)
    settings.write_text("{}")
    run(start_from=10, stop_after=10, score_config=settings, effects_output=output)
    inputs = (
        config.STEP7_OUTPUT, config.STEP1_ASSOCIATIONS, config.GWAS_CATALOG_FILE,
        config.STEP1_OUTPUT, output,
    )
    assert calls == [(*inputs, None), (*inputs, settings)]


def test_step_eleven_requires_curated_inputs_and_accepts_step_ten_output(tmp_path, monkeypatch):
    effects = tmp_path / "effects"
    eligibility = tmp_path / "eligibility"
    with pytest.raises(ValueError, match="--eligibility-output"):
        run(start_from=11, stop_after=11)
    with pytest.raises(ValueError, match="--effects-input"):
        run(start_from=11, stop_after=11, eligibility_output=eligibility)
    with pytest.raises(ValueError, match="--score-config"):
        run(start_from=10, stop_after=11, effects_output=effects, eligibility_output=eligibility)

    calls = []
    monkeypatch.setattr(pipeline_runner, "run_gwas_effects",
                        lambda *args: calls.append(args[-2]) or {"status": "effects_curated"})
    monkeypatch.setattr(pipeline_runner, "run_score_eligibility",
                        lambda *args: calls.append(args) or {"status": "eligibility_complete"})
    settings = tmp_path / "study.json"
    settings.write_text("{}")
    run(start_from=10, stop_after=11, score_config=settings,
        effects_output=effects, eligibility_output=eligibility)
    assert calls == [effects, (config.STEP7_OUTPUT, [effects], eligibility, None)]


def test_step_twelve_requires_a_checkpoint_and_accepts_step_eleven_output(tmp_path, monkeypatch):
    effects = [tmp_path / "effects"]
    eligibility = tmp_path / "eligibility"
    scores = tmp_path / "scores"
    with pytest.raises(ValueError, match="--scores-output"):
        run(start_from=12, stop_after=12, eligibility_input=eligibility)
    with pytest.raises(ValueError, match="--eligibility-input"):
        run(start_from=12, stop_after=12, scores_output=scores)
    with pytest.raises(ValueError, match="non-nested"):
        run(start_from=12, stop_after=12, eligibility_input=eligibility, scores_output=eligibility / "scores")

    calls = []
    monkeypatch.setattr(pipeline_runner, "run_score_eligibility",
                        lambda *args: calls.append(args) or {"status": "eligibility_complete"})
    monkeypatch.setattr(pipeline_runner, "run_paired_scores",
                        lambda *args: calls.append(args) or {"status": "raw_scores_complete"})
    run(start_from=11, stop_after=12, effects_input=effects,
        eligibility_output=eligibility, scores_output=scores)
    assert calls == [(config.STEP7_OUTPUT, effects, eligibility, None), (eligibility, scores)]
