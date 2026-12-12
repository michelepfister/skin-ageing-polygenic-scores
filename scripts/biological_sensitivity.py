"""Sensitivity of the biological score to its evidence increment.

The biological weight of a SNP is ``beta x (1 + increment x k)``, where ``k`` (0-3) counts
the supported evidence layers (eQTL, pQTL, skin expression). The pipeline uses an
increment of 0.1. This script reruns Step 12 for every benchmarked score with a range
of increments (default 0, 0.1, 0.25, 0.5 and 1.0) and asks whether adding functional
evidence changes agreement with the published polygenic score.

Standalone post-processing: reads the finished Step 11 checkpoints and benchmarks under
``results/scores`` and never writes there. Step 12 reruns go to a temporary directory.
It publishes a new directory (default ``results/biological_sensitivity``) containing

- ``sensitivity.tsv``: Spearman rho per benchmark, domain and increment, with the
  Fisher-z (Bonett-Wright) 95% CI and the paired-bootstrap 95% CI of the difference
  from the weighted score;
- ``evidence_support.tsv``: retained SNPs per benchmark by number of supported layers;
- ``biological_increment_sensitivity.pdf/.png``: rho against the increment;
- ``manifest.json``: inputs, outputs, parameters and the Step 12 provenance.

Checks: the rerun weighted score must reproduce the benchmark's weighted rho, the 0.1
increment must reproduce the pipeline's biological rho, and an increment of 0 must equal
the weighted score.

Usage::

    python scripts/biological_sensitivity.py [--scores-root results/scores]
        [--output results/biological_sensitivity] [--increments 0 0.1 0.25 0.5 1.0]
        [--bootstrap 10000] [--seed 20261207] [--replace]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline import config  # noqa: E402
from pipeline.paired_scores import BIOLOGICAL_INCREMENT, run_paired_scores  # noqa: E402

_FIGURES = Path(__file__).with_name("thesis_figures.py")
_spec = importlib.util.spec_from_file_location("thesis_figures", _FIGURES)
figures = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figures)

INCREMENTS = (0.0, 0.1, 0.25, 0.5, 1.0)
LAYERS = ("EQTL_SUPPORT", "PQTL_SUPPORT", "SKIN_EXPRESSION_SUPPORT")
COLOR = figures.METHOD_STYLE["biological"][0]
RHO_TOLERANCE = 1e-12


def _label(increment: float) -> str:
    return f"{increment:g}"


def _orientation(raw: np.ndarray, oriented: np.ndarray, label: str) -> int:
    """+1 or -1: the sign that turns the rerun raw score into the benchmark's oriented z-score."""
    r = float(np.corrcoef(raw, oriented)[0, 1])
    if abs(abs(r) - 1) > 1e-9:
        raise ValueError(f"{label}: rerun weighted score does not reproduce the benchmark input (r={r})")
    return 1 if r > 0 else -1


def _support(weights: pd.DataFrame) -> np.ndarray:
    return (weights[list(LAYERS)] == "supported").sum(axis=1).to_numpy()


def rerun_step12(root: Path, trait_folder: str, increments, work: Path, step7: Path,
                 expression: Path) -> dict[float, Path]:
    """Step 12 for one Step 11 checkpoint at each increment; returns the output folders."""
    outputs = {}
    for increment in increments:
        output = work / trait_folder / _label(increment)
        run_paired_scores(root / trait_folder / "11_eligibility", output, (step7, expression),
                          biological_increment=increment)
        outputs[increment] = output
    return outputs


def comparison_scores(benchmark: pd.DataFrame, weighted_column: str, domain: str,
                      runs: dict[float, Path], label: str):
    """Per-person weighted and biological scores aligned to the benchmark rows and orientation.

    Spearman's rho is unchanged by Step 13's standardization (an increasing affine map), so the
    raw sums are compared directly. As in Step 13, a model whose SNPs share one multiplier keeps
    the weighted score, so PLINK's rounding of the scaled sums cannot reorder people.
    """
    keys = benchmark[["FID", "IID"]].astype(str)
    scores, support = {}, None
    for increment, folder in runs.items():
        raw = pd.read_csv(folder / "individual_scores.tsv", sep="\t",
                          dtype={"FID": str, "IID": str, "model_id": str})
        raw = raw[raw["primary_domain"] == domain]
        if raw["model_id"].nunique() != 1:
            raise ValueError(f"{label}: expected one Step 12 model for {domain}")
        merged = keys.merge(raw, on=["FID", "IID"], how="left", validate="1:1")
        if merged["weighted_raw"].isna().any():
            raise ValueError(f"{label}: Step 12 rerun lacks benchmark participants")
        model = raw["model_id"].iloc[0]
        weights = pd.read_csv(folder / "models" / model / "weights.tsv", sep="\t", dtype=str)
        multipliers = weights["BIOLOGICAL_MULTIPLIER"].astype(float)
        sign = _orientation(merged["weighted_raw"].to_numpy(float),
                            benchmark[weighted_column].to_numpy(float), label)
        weighted = sign * merged["weighted_raw"].to_numpy(float)
        if "weighted" in scores and not np.array_equal(scores["weighted"], weighted):
            raise ValueError(f"{label}: weighted score differs between Step 12 reruns")
        scores["weighted"] = weighted
        uniform = multipliers.nunique() == 1
        scores[increment] = weighted if uniform else sign * merged["biological_raw"].to_numpy(float)
        counts = _support(weights)
        if support is not None and not np.array_equal(support, counts):
            raise ValueError(f"{label}: evidence support differs between Step 12 reruns")
        support = counts
    return scores, support


def analyse(root: Path, increments, reps: int, seed: int, work: Path, inputs: dict[str, str]):
    summary = figures._read(root / "benchmark_summary.tsv", inputs, root, text=True)
    step7 = config.STEP7_OUTPUT.resolve(strict=True)
    expression = (config.RESULTS_DIR / "02_skin_expression_scores.tsv").resolve(strict=True)
    runs, provenance, rows, support_rows = {}, {}, [], []
    for (path, domain), group in summary.groupby(["benchmark_path", "primary_domain"], sort=False):
        group = group[group["status"] == "defined"].set_index("method")
        if not {"weighted", "biological"} <= set(group.index):
            continue
        trait_folder = Path(path).parts[0]
        label = f"{path} / {domain}"
        if trait_folder not in runs:
            runs[trait_folder] = rerun_step12(root, trait_folder, increments, work, step7, expression)
            provenance[trait_folder] = {
                _label(i): json.loads((folder / "manifest.json").read_text())["outputs_sha256"]
                ["individual_scores.tsv"] for i, folder in runs[trait_folder].items()
            }
        score_id = group["published_pgs"].iloc[0]
        benchmark = figures._read(root / path / "individual_scores.tsv", inputs, root)
        published = benchmark[figures._published_column(benchmark, score_id)].to_numpy(float)
        weighted_column = figures._study_column(benchmark, "weighted", domain)
        scores, support = comparison_scores(benchmark, weighted_column, domain, runs[trait_folder], label)

        weighted_rho = figures.spearman(scores["weighted"], published)
        checks = {"weighted": weighted_rho}
        if BIOLOGICAL_INCREMENT in scores:
            checks["biological"] = figures.spearman(scores[BIOLOGICAL_INCREMENT], published)
        for method, rho in checks.items():
            if abs(rho - float(group.at[method, "spearman_rho"])) > RHO_TOLERANCE:
                raise ValueError(f"{label}: rerun {method} rho {rho} differs from the pipeline value")
        if 0.0 in scores and not np.array_equal(scores[0.0], scores["weighted"]):
            raise ValueError(f"{label}: increment 0 does not reproduce the weighted score")

        # A fresh generator per comparison: intervals do not depend on which other traits are run.
        draws = figures.bootstrap_spearman(published, scores, reps, np.random.default_rng(seed))
        n = len(published)
        info = {
            "trait": group["trait"].iloc[0], "primary_domain": domain, "published_pgs": score_id,
            "benchmark_path": path, "retained_snps": len(support), "sample_count": n,
        }
        support_rows.append({**info, **{f"snps_{k}_layers": int((support == k).sum()) for k in range(4)}})
        for increment in increments:
            rho = figures.spearman(scores[increment], published)
            low, high = figures.fisher_ci(rho, n)
            d_low, d_high = figures.percentile_ci(draws[increment] - draws["weighted"])
            rows.append({
                **info, "increment": increment,
                "multiplier_range": f"1-{1 + 3 * increment:g}",
                "spearman_rho": rho, "rho_ci_low": low, "rho_ci_high": high,
                "weighted_rho": weighted_rho, "delta_vs_weighted": rho - weighted_rho,
                "delta_ci_low": d_low, "delta_ci_high": d_high,
                "rank_correlation_with_weighted": figures.spearman(scores[increment], scores["weighted"]),
            })
    if not rows:
        raise ValueError("No benchmark has both weighted and biological scores")
    return pd.DataFrame(rows), pd.DataFrame(support_rows), provenance


def plot(table: pd.DataFrame, output: Path) -> list[str]:
    """Small multiples: rho against the increment, one panel per benchmark and domain.

    Every panel has the same y-span centred on its weighted rho (dashed line), so slopes
    compare across panels. The band is the weighted rho plus the paired-bootstrap 95% CI of
    the difference from the weighted score.
    """
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    groups = [g.sort_values("increment") for _, g in table.groupby(["benchmark_path", "primary_domain"],
                                                                    sort=False)]
    groups.sort(key=lambda g: -g["weighted_rho"].iloc[0])
    deviations = pd.concat([g[["delta_ci_low", "delta_ci_high"]] for g in groups]).abs().to_numpy()
    half = max(0.05, float(np.nanmax(deviations)) * 1.15)
    columns = 3
    rows = math.ceil(len(groups) / columns)
    fig = Figure(figsize=(7.2, 1.75 * rows + 0.6), layout="constrained")
    axes = fig.subplots(rows, columns, squeeze=False)
    for ax, group in zip(axes.flat, groups):
        first = group.iloc[0]
        x = group["increment"].to_numpy(float)
        centre = float(first["weighted_rho"])
        ax.axhline(centre, color=figures.SECONDARY_INK, linewidth=0.9, linestyle=(0, (3, 2)), zorder=1)
        ax.axvline(BIOLOGICAL_INCREMENT, color=figures.AXIS, linewidth=0.9, linestyle=(0, (1, 2)), zorder=1)
        ax.fill_between(x, centre + group["delta_ci_low"], centre + group["delta_ci_high"],
                        color=COLOR, alpha=0.18, linewidth=0, zorder=1)
        ax.plot(x, group["spearman_rho"], color=COLOR, linewidth=2, marker="o", markersize=5,
                markeredgecolor="white", markeredgewidth=1, zorder=3)
        ax.set_ylim(centre - half, centre + half)
        # 0.1 sits too close to 0 for a label; the dotted line marks it as the pipeline value.
        ticks = [v for v in x if v != BIOLOGICAL_INCREMENT]
        ax.set_xticks(ticks, [f"{v:g}" for v in ticks], fontsize=7)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.tick_params(axis="y", labelsize=7, length=0)
        ax.tick_params(axis="x", length=0)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(figures.AXIS)
        ax.grid(axis="y", color=figures.GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        trait = first["trait"].replace(" (mean of both)", "")
        domain = first["primary_domain"].replace("_", " ")
        ax.set_title(f"{trait}\n{domain} · {int(first['retained_snps'])} SNPs", fontsize=8, loc="left")
    for ax in list(axes.flat)[len(groups):]:
        ax.set_visible(False)
    fig.supxlabel("Biological increment per supported evidence layer "
                  f"(0 = weighted score; dotted line = pipeline value {BIOLOGICAL_INCREMENT:g})", fontsize=8)
    fig.supylabel("Spearman ρ with the published polygenic score", fontsize=8)
    return figures._save(fig, output, "biological_increment_sensitivity")


def run(scores_root: Path, output: Path, increments=INCREMENTS, reps: int = 10_000,
        seed: int = 20261207, replace: bool = False) -> dict:
    root = scores_root.resolve(strict=True)
    output = output.resolve()
    if output == root or root in output.parents or output in root.parents:
        raise ValueError("The output directory must be outside the scores root")
    if output.exists():
        if not replace:
            raise FileExistsError(f"{output} exists; pass --replace to regenerate it")
        manifest = output / "manifest.json"
        if not manifest.is_file() or json.loads(manifest.read_text())["generator"] != Path(__file__).name:
            raise ValueError(f"{output} was not written by this script; refusing to replace it")
    increments = tuple(sorted({float(i) for i in increments}))
    if any(not math.isfinite(i) or i < 0 for i in increments):
        raise ValueError("Increments must be finite and non-negative")
    if 0.0 not in increments:
        raise ValueError("Include increment 0 (the weighted score) as the reference")
    if reps < 1000:
        raise ValueError("Use at least 1000 bootstrap replicates")
    figures._style()
    inputs: dict[str, str] = {}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".biological-sensitivity-", dir=output.parent) as scratch:
        scratch = Path(scratch)
        table, support, provenance = analyse(root, increments, reps, seed, scratch / "step12", inputs)
        stage = scratch / "output"
        stage.mkdir()
        table.to_csv(stage / "sensitivity.tsv", sep="\t", index=False, lineterminator="\n",
                     float_format="%.6g")
        support.to_csv(stage / "evidence_support.tsv", sep="\t", index=False, lineterminator="\n")
        files = ["sensitivity.tsv", "evidence_support.tsv", *plot(table, stage)]
        import matplotlib

        manifest = {
            "generator": Path(__file__).name,
            "question": "Does adding functional evidence to the GWAS weights change agreement "
                        "with the published polygenic score?",
            "biological_weight": "beta x (1 + increment x supported layers); layers: eQTL, pQTL, "
                                 "skin expression",
            "pipeline_increment": BIOLOGICAL_INCREMENT,
            "increments": list(increments),
            "scores_root": scores_root.as_posix(),
            "step12_inputs": {"step7": str(config.STEP7_OUTPUT),
                              "skin_expression": str(config.RESULTS_DIR / "02_skin_expression_scores.tsv")},
            "step12_individual_scores_sha256": provenance,
            "rho_ci_method": figures.FISHER_METHOD,
            "delta_ci_method": (figures.BOOTSTRAP_METHOD
                                + " (same resamples for all increments; fresh generator per comparison)"),
            "bootstrap_replicates": reps, "seed": seed,
            "multiple_comparison_adjustment": "none",
            "software": {"numpy": np.__version__, "pandas": pd.__version__,
                         "matplotlib": matplotlib.__version__},
            "inputs_sha256": dict(sorted(inputs.items())),
            "outputs_sha256": {name: figures._sha256(stage / name) for name in sorted(files)},
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        if output.exists():
            shutil.rmtree(output)
        stage.rename(output)
    return manifest


def replot(output: Path) -> dict:
    """Redraw the figure from an existing ``sensitivity.tsv`` without rerunning Step 12."""
    output = output.resolve(strict=True)
    path = output / "manifest.json"
    manifest = json.loads(path.read_text())
    if manifest.get("generator") != Path(__file__).name:
        raise ValueError(f"{output} was not written by this script")
    table_path = output / "sensitivity.tsv"
    if figures._sha256(table_path) != manifest["outputs_sha256"]["sensitivity.tsv"]:
        raise ValueError(f"{table_path} differs from its manifest fingerprint")
    figures._style()
    table = pd.read_csv(table_path, sep="\t")
    for name in plot(table, output):
        manifest["outputs_sha256"][name] = figures._sha256(output / name)
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--scores-root", type=Path, default=Path("results/scores"))
    parser.add_argument("--output", type=Path, default=Path("results/biological_sensitivity"))
    parser.add_argument("--increments", type=float, nargs="+", default=list(INCREMENTS))
    parser.add_argument("--bootstrap", type=int, default=10_000, help="Bootstrap replicates")
    parser.add_argument("--seed", type=int, default=20261207, help="Bootstrap random seed")
    parser.add_argument("--replace", action="store_true",
                        help="Regenerate an output directory previously written by this script")
    parser.add_argument("--replot", action="store_true",
                        help="Only redraw the figure of an existing output directory")
    args = parser.parse_args()
    if args.replot:
        replot(args.output)
        print(f"Redrew the figure in {args.output}")
        return
    manifest = run(args.scores_root, args.output, args.increments, args.bootstrap, args.seed, args.replace)
    print(f"Wrote {len(manifest['outputs_sha256'])} files to {args.output}")


if __name__ == "__main__":
    main()
