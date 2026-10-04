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
    qtl["GWAS_P_VALUE"] = "1e-9"
    for step in range(2, 8):
        monkeypatch.setattr(config, f"STEP{step}_OUTPUT", tmp_path / f"{step}.tsv")
    for step, frame in [(2, skin), (3, qtl), (4, literature), (5, pathway)]:
        frame.to_csv(getattr(config, f"STEP{step}_OUTPUT"), sep="\t", index=False)
    run(start_from=6, stop_after=7)
    first = [config.STEP6_OUTPUT.read_bytes(), config.STEP7_OUTPUT.read_bytes()]
    result = pd.read_csv(config.STEP7_OUTPUT, sep="\t")
    assert len(result) == len(qtl) == result.SNP.nunique()
    source = pd.read_csv(config.STEP3_OUTPUT, sep="\t")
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
    assert max(pipeline_runner.STEPS) == 9
