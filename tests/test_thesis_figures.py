"""Tests for the standalone thesis figure and confidence-interval script."""

from __future__ import annotations

import importlib.util
import json
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "thesis_figures.py"
spec = importlib.util.spec_from_file_location("thesis_figures", SCRIPT)
tf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tf)


def test_fisher_ci_matches_closed_form_at_zero():
    low, high = tf.fisher_ci(0.0, 103)
    expected = math.tanh(tf.Z_95 * 0.1)  # se = sqrt(1 / 100)
    assert low == pytest.approx(-expected) and high == pytest.approx(expected)


def test_fisher_ci_uses_wider_spearman_variance_and_is_asymmetric():
    low, high = tf.fisher_ci(0.5, 100)
    pearson_se = 1 / math.sqrt(97)
    pearson = (math.tanh(math.atanh(0.5) - tf.Z_95 * pearson_se),
               math.tanh(math.atanh(0.5) + tf.Z_95 * pearson_se))
    assert low < pearson[0] and high > pearson[1]
    assert 0.5 - low > high - 0.5
    assert tf.fisher_ci(1.0, 50) == (1.0, 1.0)
    assert all(math.isnan(value) for value in tf.fisher_ci(0.2, 3))


def _average_ranks(values):
    ordered = sorted(values)
    return [sum(i + 1 for i, v in enumerate(ordered) if v == value) / ordered.count(value)
            for value in values]


def test_spearman_uses_average_ranks_for_ties():
    x = [1, 2, 2, 3, 5, 5, 5, 8]
    y = [2, 1, 4, 3, 6, 5, 7, 7]
    expected = np.corrcoef(_average_ranks(x), _average_ranks(y))[0, 1]
    assert tf.spearman(x, y) == pytest.approx(expected)


def test_bootstrap_is_paired_and_reproducible():
    rng = np.random.default_rng(1)
    published = rng.normal(size=80)
    score = published + rng.normal(size=80)
    first = tf.bootstrap_spearman(published, {"a": score, "b": score.copy()}, 1000,
                                  np.random.default_rng(7))
    second = tf.bootstrap_spearman(published, {"a": score}, 1000, np.random.default_rng(7))
    assert np.array_equal(first["a"], first["b"])  # same resamples for every method
    assert np.array_equal(first["a"], second["a"])  # fixed seed reproduces draws
    low, high = tf.percentile_ci(first["a"])
    assert low < tf.spearman(score, published) < high


def _write(path, frame):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


@pytest.fixture
def scores_root(tmp_path):
    rng = np.random.default_rng(3)
    n = 120
    published = rng.normal(size=n)
    study = {
        "weighted": published + rng.normal(scale=2, size=n),
        "equal": np.sign(published + rng.normal(scale=3, size=n)),
        "biological": published + rng.normal(scale=2, size=n),
    }
    root = tmp_path / "scores"
    path = "trait_x/benchmarks/PGS000001"
    _write(root / path / "individual_scores.tsv", pd.DataFrame({
        "FID": "0", "IID": [f"S{i:03d}" for i in range(n)], "pgs000001_raw": published,
        **{f"{method}_higher_x_z": values for method, values in study.items()},
    }))
    _write(root / "trait_x/13_standardized/snp_selection_counts.tsv", pd.DataFrame([{
        "analysis_id": "A", "phenotype": "Trait X", "primary_domain": "inflammation",
        "candidates": 20, "verified": 15, "qc_passing": 12, "retained": 7,
    }]))
    summary = pd.DataFrame([{
        "trait": "Trait X", "primary_domain": "inflammation", "published_pgs": "PGS000001",
        "method": method, "spearman_rho": repr(tf.spearman(values, published)), "sample_count": n,
        "status": "defined", "retained_snps": "" if method == "biological" else 7,
        "published_variants": 100, "used_published_variants": 90, "detail": "", "benchmark_path": path,
    } for method, values in study.items()])
    _write(root / "benchmark_summary.tsv", summary)
    return root


def test_run_writes_ci_table_figures_and_preserves_inputs(scores_root, tmp_path):
    before = {p: p.read_bytes() for p in scores_root.rglob("*") if p.is_file()}
    output = tmp_path / "figures"
    manifest = tf.run(scores_root, output, reps=1000, seed=5)

    assert {p: p.read_bytes() for p in scores_root.rglob("*") if p.is_file()} == before
    assert set(manifest["outputs_sha256"]) == {
        "benchmark_summary_ci.tsv", "benchmark_agreement_forest.pdf", "benchmark_agreement_forest.png",
        "snp_selection_funnel.pdf", "snp_selection_funnel.png",
    }
    original = pd.read_csv(scores_root / "benchmark_summary.tsv", sep="\t", dtype=str, keep_default_na=False)
    table = pd.read_csv(output / "benchmark_summary_ci.tsv", sep="\t", dtype=str, keep_default_na=False)
    unchanged = [c for c in original.columns if c != "retained_snps"]
    assert table[unchanged].equals(original[unchanged])
    assert set(table["retained_snps"]) == {"7"}  # blank biological count filled from Step 11
    rows = table.set_index("method")
    for method in ("weighted", "equal", "biological"):
        low, rho, high = (float(rows.at[method, c]) for c in ("rho_ci_low", "spearman_rho", "rho_ci_high"))
        assert low < rho < high
    assert rows.at["weighted", "delta_vs_weighted"] == ""
    assert float(rows.at["equal", "delta_ci_low"]) < float(rows.at["equal", "delta_ci_high"])
    assert json.loads((output / "manifest.json").read_text())["seed"] == 5


def test_intervals_do_not_depend_on_other_comparisons(scores_root):
    alone, _ = tf.build_table(scores_root, 200, 5, {})
    shutil.copytree(scores_root / "trait_x", scores_root / "trait_a")
    summary = pd.read_csv(scores_root / "benchmark_summary.tsv", sep="\t", dtype=str, keep_default_na=False)
    other = summary.assign(trait="Trait A", benchmark_path="trait_a/benchmarks/PGS000001")
    _write(scores_root / "benchmark_summary.tsv", pd.concat([other, summary]))
    together, _ = tf.build_table(scores_root, 200, 5, {})

    together = together[together["trait"] == "Trait X"].reset_index(drop=True)
    columns = ["rho_bootstrap_ci_low", "rho_bootstrap_ci_high", "delta_ci_low", "delta_ci_high"]
    assert together[columns].equals(alone[columns].reset_index(drop=True))


def test_run_refuses_to_overwrite_and_checks_pipeline_rho(scores_root, tmp_path):
    output = tmp_path / "figures"
    tf.run(scores_root, output, reps=1000)
    with pytest.raises(FileExistsError):
        tf.run(scores_root, output, reps=1000)
    tf.run(scores_root, output, reps=1000, replace=True)

    foreign = tmp_path / "foreign"
    foreign.mkdir()
    with pytest.raises(ValueError, match="not written by this script"):
        tf.run(scores_root, foreign, reps=1000, replace=True)

    summary_path = scores_root / "benchmark_summary.tsv"
    summary = pd.read_csv(summary_path, sep="\t", dtype=str, keep_default_na=False)
    summary.loc[0, "spearman_rho"] = "0.999"
    summary.to_csv(summary_path, sep="\t", index=False)
    with pytest.raises(ValueError, match="differs from the pipeline value"):
        tf.run(scores_root, tmp_path / "other", reps=1000)
