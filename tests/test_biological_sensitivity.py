"""Tests for the biological-increment sensitivity script."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "biological_sensitivity.py"
spec = importlib.util.spec_from_file_location("biological_sensitivity", SCRIPT)
bs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bs)

IDS = ("A", "B", "C", "D")
WEIGHTED = np.array([0.3, -0.1, 0.2, 0.0])


def _step12(folder: Path, increment: float, multipliers, biological) -> Path:
    model = folder / "models" / "001"
    model.mkdir(parents=True)
    pd.DataFrame({
        "FID": "0", "IID": IDS, "primary_domain": "pigmentation", "model_id": "001",
        "weighted_raw": WEIGHTED, "biological_raw": biological,
    }).to_csv(folder / "individual_scores.tsv", sep="\t", index=False)
    support = [round((m - 1) / increment) if increment else k for m, k in multipliers]
    pd.DataFrame({
        "ID": [f"rs{i}" for i in range(len(multipliers))],
        "EQTL_SUPPORT": ["supported" if k >= 1 else "no_support" for k in support],
        "PQTL_SUPPORT": ["supported" if k >= 2 else "unavailable" for k in support],
        "SKIN_EXPRESSION_SUPPORT": ["supported" if k >= 3 else "no_support" for k in support],
        "BIOLOGICAL_MULTIPLIER": [m for m, _ in multipliers],
    }).to_csv(model / "weights.tsv", sep="\t", index=False)
    return folder


def _benchmark(sign: int) -> pd.DataFrame:
    centred = WEIGHTED - WEIGHTED.mean()
    return pd.DataFrame({"FID": "0", "IID": IDS, "weighted_higher_x_z": sign * centred / centred.std()})


@pytest.mark.parametrize("sign", [1, -1])
def test_comparison_scores_follow_benchmark_orientation(tmp_path, sign):
    biological = np.array([0.5, -0.1, 0.1, 0.05])
    runs = {
        0.0: _step12(tmp_path / "0", 0.0, [(1.0, 2), (1.0, 0)], WEIGHTED),
        0.5: _step12(tmp_path / "0.5", 0.5, [(2.0, 2), (1.0, 0)], biological),
    }
    scores, support = bs.comparison_scores(_benchmark(sign), "weighted_higher_x_z", "pigmentation",
                                           runs, "test")
    assert np.array_equal(scores["weighted"], sign * WEIGHTED)
    assert np.array_equal(scores[0.0], scores["weighted"])
    assert np.array_equal(scores[0.5], sign * biological)
    assert support.tolist() == [2, 0]


def test_shared_multiplier_keeps_weighted_score(tmp_path):
    rounded = 1.3 * WEIGHTED + np.array([1e-6, 0, 0, 0])  # PLINK rounding noise
    runs = {0.1: _step12(tmp_path / "0.1", 0.1, [(1.3, 3), (1.3, 3)], rounded)}
    scores, _ = bs.comparison_scores(_benchmark(1), "weighted_higher_x_z", "pigmentation", runs, "test")
    assert np.array_equal(scores[0.1], WEIGHTED)


def test_rerun_must_reproduce_benchmark_input(tmp_path):
    runs = {0.0: _step12(tmp_path / "0", 0.0, [(1.0, 0)], WEIGHTED)}
    benchmark = _benchmark(1)
    benchmark["weighted_higher_x_z"] = [0.0, 1.0, -1.0, 0.5]
    with pytest.raises(ValueError, match="does not reproduce"):
        bs.comparison_scores(benchmark, "weighted_higher_x_z", "pigmentation", runs, "test")


@pytest.mark.parametrize(("increments", "message"), [
    ((0.1, 0.5), "Include increment 0"),
    ((0.0, -0.1), "non-negative"),
])
def test_run_rejects_invalid_increments(tmp_path, increments, message):
    with pytest.raises(ValueError, match=message):
        bs.run(tmp_path, tmp_path.parent / f"{tmp_path.name}-out", increments)
