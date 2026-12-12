"""Thesis figures and 95% confidence intervals for the published-PGS benchmarks.

Standalone post-processing: reads finished pipeline outputs under ``results/scores``
and never writes there. It publishes a new directory (default
``results/thesis_figures``) containing

- ``benchmark_summary_ci.tsv``: ``benchmark_summary.tsv`` plus 95% confidence
  intervals, recomputed from the per-person benchmark scores;
- ``benchmark_agreement_forest.pdf/.png``: Spearman rho with 95% CIs per trait,
  domain and weighting method;
- ``snp_selection_funnel.pdf/.png``: SNP counts through Steps 10-11 per score;
- ``manifest.json``: input and output SHA-256 fingerprints and all parameters.

See docs/benchmark_confidence_intervals.md for the statistical methods.

Usage::

    python scripts/thesis_figures.py [--scores-root results/scores]
                                     [--output results/thesis_figures]
                                     [--bootstrap 10000] [--seed 20261207] [--replace]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

METHODS = ("weighted", "equal", "biological")
METHOD_LABELS = {"weighted": "Weighted", "equal": "Equal weight", "biological": "Biological"}
# Categorical slots 1-3 of the validated reference palette (all-pairs CVD safe);
# marker shapes give a second, colour-independent identity channel.
METHOD_STYLE = {
    "weighted": ("#257de0", "o"),
    "equal": ("#f47230", "s"),
    "biological": ("#00b894", "D"),
}
# Ordinal one-hue ramp for the selection funnel (validated light -> dark).
STAGES = (
    ("candidates", "Prioritised candidates in the domain", "#84b9f3"),
    ("verified", "Verified GWAS effect", "#338ced"),
    ("qc_passing", "Passed allele and genotype checks", "#1b64be"),
    ("retained", "Retained after LD clumping (scored)", "#0e3d7e"),
)
STAGE_COUNTS = ("candidates", "verified", "qc_passing")
INK, SECONDARY_INK, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
Z_95 = 1.959963984540054  # standard normal 0.975 quantile
RHO_TOLERANCE = 1e-12
CI_COLUMNS = (
    "rho_ci_low", "rho_ci_high", "rho_ci_method",
    "rho_bootstrap_ci_low", "rho_bootstrap_ci_high",
    "delta_vs_weighted", "delta_ci_low", "delta_ci_high", "delta_ci_method",
    "candidates", "verified", "qc_passing",
)
FISHER_METHOD = "Fisher z, Bonett-Wright (2000) variance for Spearman"
BOOTSTRAP_METHOD = "paired percentile bootstrap over individuals"


# --------------------------------------------------------------------------- statistics

def spearman(x, y) -> float:
    """Spearman rho as Pearson correlation of average ranks (matches the pipeline)."""
    ranks = pd.DataFrame({"x": np.asarray(x, float), "y": np.asarray(y, float)}).rank()
    return float(ranks["x"].corr(ranks["y"]))


def fisher_ci(rho: float, n: int, z: float = Z_95) -> tuple[float, float]:
    """Confidence interval for Spearman rho on the Fisher z scale.

    Uses the Bonett & Wright (2000) variance for Spearman's rho,
    (1 + rho^2 / 2) / (n - 3), which is wider than the Pearson variance 1 / (n - 3).
    """
    if not math.isfinite(rho) or n <= 3:
        return math.nan, math.nan
    if abs(rho) >= 1:
        return rho, rho
    se = math.sqrt((1 + rho * rho / 2) / (n - 3))
    centre = math.atanh(rho)
    return math.tanh(centre - z * se), math.tanh(centre + z * se)


def _column_ranks(matrix: np.ndarray) -> np.ndarray:
    """Average ranks within each column (ties share their mean rank)."""
    return pd.DataFrame(matrix).rank(axis=0).to_numpy()


def _column_correlations(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    denominator = np.sqrt((a * a).sum(axis=0) * (b * b).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(denominator > 0, (a * b).sum(axis=0) / denominator, np.nan)


def bootstrap_spearman(published, scores: dict[str, np.ndarray], reps: int,
                       rng: np.random.Generator, chunk: int = 1000) -> dict[str, np.ndarray]:
    """Bootstrap Spearman rho for several scores against one published score.

    Every replicate resamples individuals with replacement and uses the same
    indices for all scores, so differences between methods are paired. Each
    replicate is re-ranked, as Spearman's rho of the resample requires.
    """
    published = np.asarray(published, float)
    n = len(published)
    draws = {method: [] for method in scores}
    remaining = reps
    while remaining:
        size = min(chunk, remaining)
        index = rng.integers(0, n, size=(n, size))
        reference = _column_ranks(published[index])
        for method, values in scores.items():
            draws[method].append(_column_correlations(_column_ranks(np.asarray(values, float)[index]),
                                                      reference))
        remaining -= size
    return {method: np.concatenate(parts) for method, parts in draws.items()}


def percentile_ci(values: np.ndarray) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if not len(finite):
        return math.nan, math.nan
    low, high = np.quantile(finite, [0.025, 0.975])
    return float(low), float(high)


# --------------------------------------------------------------------------- inputs

def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read(path: Path, inputs: dict[str, str], root: Path, *, text: bool = False) -> pd.DataFrame:
    inputs[path.relative_to(root).as_posix()] = _sha256(path)
    if text:  # keep every value exactly as written, for verbatim copying
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return pd.read_csv(path, sep="\t", dtype={"FID": str, "IID": str})


def _one(columns, label) -> str:
    if len(columns) != 1:
        raise ValueError(f"Expected one {label} column, found {list(columns)}")
    return columns[0]


def _published_column(frame: pd.DataFrame, score_id: str) -> str:
    """The published score as compared by the pipeline (direction-aligned if reversed)."""
    prefix = f"{score_id.lower()}_"
    candidates = [c for c in frame.columns if c.startswith(prefix)]
    aligned = [c for c in candidates if c != f"{prefix}raw"]
    return _one(aligned, "aligned published score") if aligned else _one(candidates, "published score")


def _study_column(frame: pd.DataFrame, method: str, domain: str) -> str | None:
    multi = [c for c in frame.columns if c.startswith(f"{method}_") and c.endswith(f"_z_{domain}")]
    if multi:
        return _one(multi, f"{method} {domain} score")
    single = [c for c in frame.columns if c.startswith(f"{method}_") and c.endswith("_z")]
    return _one(single, f"{method} score") if single else None


def _separate_biological(root, trait_folder, domain, benchmark, weighted, inputs):
    """Biological z-scores from the separate biological Step 13 run, oriented like the benchmark."""
    path = root / trait_folder / "biological" / "13_standardized" / "individual_scores.tsv"
    scores = _read(path, inputs, root)
    scores = scores[scores["primary_domain"] == domain]
    merged = benchmark[["FID", "IID", weighted]].merge(
        scores[["FID", "IID", "weighted_z", "biological_z"]], on=["FID", "IID"], how="left", validate="1:1",
    )
    if merged["biological_z"].isna().any():
        raise ValueError(f"{path}: biological scores are missing for benchmark participants")
    for sign in (1, -1):
        if np.allclose(sign * merged["weighted_z"], merged[weighted], rtol=0, atol=1e-12):
            return sign * merged["biological_z"].to_numpy(float)
    raise ValueError(f"{path}: weighted scores do not reproduce the benchmark input")


def load_comparisons(root: Path, inputs: dict[str, str]):
    """Yield one comparison per (benchmark, domain) with per-person vectors."""
    summary = _read(root / "benchmark_summary.tsv", inputs, root, text=True)
    for (path, domain), rows in summary.groupby(["benchmark_path", "primary_domain"], sort=False):
        defined = rows[rows["status"] == "defined"]
        if defined.empty:
            yield rows, None
            continue
        score_id = rows["published_pgs"].iloc[0]
        benchmark = _read(root / path / "individual_scores.tsv", inputs, root)
        published_column = _published_column(benchmark, score_id)
        published = benchmark[published_column].to_numpy(float)
        study = {}
        for method in defined["method"]:
            column = _study_column(benchmark, method, domain)
            if column is not None:
                study[method] = benchmark[column].to_numpy(float)
            elif method == "biological":
                weighted = _study_column(benchmark, "weighted", domain)
                study[method] = _separate_biological(
                    root, Path(path).parts[0], domain, benchmark, weighted, inputs,
                )
            else:
                raise ValueError(f"{path}: no per-person {method} scores for {domain}")
        values = [published, *study.values()]
        if any(not np.isfinite(v).all() for v in values):
            raise ValueError(f"{path}: non-finite per-person scores")
        trait_folder = Path(path).parts[0]
        counts = _read(root / trait_folder / "13_standardized" / "snp_selection_counts.tsv", inputs, root)
        counts = counts[counts["primary_domain"] == domain]
        if len(counts) != 1:
            raise ValueError(f"{trait_folder}: expected one SNP selection row for {domain}")
        yield rows, {"published": published, "study": study, "counts": counts.iloc[0].to_dict()}


# --------------------------------------------------------------------------- table

def _text(value) -> str:
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    return "" if not math.isfinite(value) else f"{float(value):.6g}"


def build_table(root: Path, reps: int, seed: int, inputs: dict[str, str]):
    """Original summary columns verbatim, plus confidence-interval and count columns."""
    output, undefined = [], {}
    for rows, data in load_comparisons(root, inputs):
        rows = rows.copy()
        for column in CI_COLUMNS:
            rows[column] = ""
        if data is None:
            output.append(rows)
            continue
        counts = data["counts"]
        # A fresh generator per comparison: intervals do not depend on which other traits are run.
        draws = bootstrap_spearman(data["published"], data["study"], reps, np.random.default_rng(seed))
        for index, row in rows.iterrows():
            method = row["method"]
            if row["status"] != "defined":
                continue
            rho = spearman(data["study"][method], data["published"])
            if abs(rho - float(row["spearman_rho"])) > RHO_TOLERANCE:
                raise ValueError(
                    f"Recomputed rho {rho} differs from the pipeline value {row['spearman_rho']} "
                    f"for {row['trait']} / {row['primary_domain']} / {method}"
                )
            n = int(float(row["sample_count"]))
            low, high = fisher_ci(rho, n)
            boot_low, boot_high = percentile_ci(draws[method])
            key = f"{row['benchmark_path']}|{row['primary_domain']}|{method}"
            undefined[key] = int((~np.isfinite(draws[method])).sum())
            update = {
                "rho_ci_low": low, "rho_ci_high": high, "rho_ci_method": FISHER_METHOD,
                "rho_bootstrap_ci_low": boot_low, "rho_bootstrap_ci_high": boot_high,
                "candidates": counts["candidates"], "verified": counts["verified"],
                "qc_passing": counts["qc_passing"],
            }
            if row["retained_snps"] == "":
                update["retained_snps"] = counts["retained"]
            elif int(row["retained_snps"]) != int(counts["retained"]):
                raise ValueError(f"Retained SNP count disagrees for {key}")
            if method != "weighted" and "weighted" in draws:
                weighted_rho = spearman(data["study"]["weighted"], data["published"])
                d_low, d_high = percentile_ci(draws[method] - draws["weighted"])
                update.update(delta_vs_weighted=rho - weighted_rho, delta_ci_low=d_low,
                              delta_ci_high=d_high, delta_ci_method=BOOTSTRAP_METHOD)
            for column, value in update.items():
                rows.at[index, column] = _text(value)
        output.append(rows)
    return pd.concat(output, ignore_index=True), undefined


# --------------------------------------------------------------------------- figures

def _style():
    import matplotlib

    matplotlib.use("Agg")
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": SECONDARY_INK, "ytick.color": INK, "xtick.labelcolor": SECONDARY_INK,
        "pdf.fonttype": 42, "svg.fonttype": "none",
    })


def _groups(table: pd.DataFrame) -> list[pd.DataFrame]:
    """Scored trait/domain groups, ordered by the weighted rho (highest first)."""
    defined = table[table["status"] == "defined"].copy()
    numeric = ["spearman_rho", "rho_ci_low", "rho_ci_high", "retained_snps", *STAGE_COUNTS]
    defined[numeric] = defined[numeric].apply(pd.to_numeric)
    groups = [g for _, g in defined.groupby(["benchmark_path", "primary_domain"], sort=False)]

    def order(group):
        weighted = group.loc[group["method"] == "weighted", "spearman_rho"]
        return -float(weighted.iloc[0]) if len(weighted) else math.inf
    return sorted(groups, key=order)


def _label(group: pd.DataFrame) -> str:
    row = group.iloc[0]
    trait = row["trait"].replace(" (mean of both)", "")
    domain = row["primary_domain"].replace("_", " ")
    snps = int(row["retained_snps"])
    return f"{trait}\n{domain} · {snps} SNP{'s' if snps != 1 else ''}"


def _finish_axes(ax):
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _save(fig, output: Path, stem: str) -> list[str]:
    fig.savefig(output / f"{stem}.pdf", metadata={"CreationDate": None})
    fig.savefig(output / f"{stem}.png", dpi=300, metadata={"Software": None})
    return [f"{stem}.pdf", f"{stem}.png"]


def forest_plot(table: pd.DataFrame, output: Path) -> list[str]:
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    groups = _groups(table)
    fig = Figure(figsize=(7.0, 0.72 * len(groups) + 1.3), layout="constrained")
    ax = fig.subplots()
    offsets = {"weighted": -0.24, "equal": 0.0, "biological": 0.24}
    for position, group in enumerate(groups):
        for _, row in group.iterrows():
            color, marker = METHOD_STYLE[row["method"]]
            y = position + offsets[row["method"]]
            ax.plot([row["rho_ci_low"], row["rho_ci_high"]], [y, y], color=color, linewidth=2,
                    solid_capstyle="round", zorder=2)
            ax.scatter(row["spearman_rho"], y, s=44, marker=marker, color=color, edgecolor="white",
                       linewidth=1.4, zorder=3)
    ax.axvline(0, color=SECONDARY_INK, linewidth=0.9, zorder=1)
    ax.set_yticks(range(len(groups)), [_label(group) for group in groups])
    ax.set_ylim(len(groups) - 0.45, -0.55)
    ax.set_xlabel("Spearman ρ with the published polygenic score (95% CI)")
    _finish_axes(ax)
    handles = [
        Line2D([], [], color=METHOD_STYLE[m][0], marker=METHOD_STYLE[m][1], markersize=7,
               markeredgewidth=0, linewidth=2, label=METHOD_LABELS[m])
        for m in METHODS if m in set(table["method"])
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(handles),
              frameon=False, handlelength=2.2, borderaxespad=0.3)
    return _save(fig, output, "benchmark_agreement_forest")


def funnel_plot(table: pd.DataFrame, output: Path) -> list[str]:
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    groups = _groups(table)
    fig = Figure(figsize=(7.0, 0.52 * len(groups) + 1.5), layout="constrained")
    ax = fig.subplots()
    largest = max(int(g.iloc[0]["candidates"]) for g in groups)
    for position, group in enumerate(groups):
        row = group.iloc[0]
        counts = [int(row[name]) if name != "retained" else int(row["retained_snps"])
                  for name, _, _ in STAGES]
        if counts != sorted(counts, reverse=True):
            raise ValueError(f"SNP counts must not increase through the stages: {counts}")
        # Each segment ends at its stage count; the surface-coloured edge is the 2px gap.
        ends = counts[::-1]
        starts = [0, *ends[:-1]]
        for (_, _, color), start, end in zip(STAGES[::-1], starts, ends):
            if end > start:
                ax.barh(position, end - start, left=start, height=0.56, color=color,
                        edgecolor="white", linewidth=1.2)
        ax.text(counts[0] + largest * 0.015, position, f"{counts[-1]} of {counts[0]} scored",
                va="center", ha="left", color=SECONDARY_INK, fontsize=8)
    ax.set_yticks(range(len(groups)), [_label(group).split(" · ")[0] for group in groups])
    ax.set_ylim(len(groups) - 0.4, -0.6)
    ax.set_xlim(0, largest * 1.22)
    ax.set_xlabel("Number of SNPs")
    _finish_axes(ax)
    handles = [Patch(color=color, label=label) for _, label, color in STAGES]
    # Two columns fill top-to-bottom; this order reads in stage order row by row.
    handles = [handles[0], handles[2], handles[1], handles[3]]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False,
              borderaxespad=0.3)
    return _save(fig, output, "snp_selection_funnel")


# --------------------------------------------------------------------------- main

def run(scores_root: Path, output: Path, reps: int = 10_000, seed: int = 20261207,
        replace: bool = False) -> dict:
    root = scores_root.resolve(strict=True)
    output = output.resolve()
    if output == root or root in output.parents or output in root.parents:
        raise ValueError("The output directory must be outside the scores root")
    if output.exists():
        if not replace:
            raise FileExistsError(f"{output} exists; pass --replace to regenerate it")
        if not (output / "manifest.json").is_file() or json.loads(
            (output / "manifest.json").read_text())["generator"] != Path(__file__).name:
            raise ValueError(f"{output} was not written by this script; refusing to replace it")
    if reps < 1000:
        raise ValueError("Use at least 1000 bootstrap replicates")
    _style()
    inputs: dict[str, str] = {}
    table, undefined = build_table(root, reps, seed, inputs)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".thesis-figures-", dir=output.parent) as scratch:
        stage = Path(scratch) / "output"
        stage.mkdir()
        table.to_csv(stage / "benchmark_summary_ci.tsv", sep="\t", index=False, lineterminator="\n")
        files = ["benchmark_summary_ci.tsv", *forest_plot(table, stage), *funnel_plot(table, stage)]
        import matplotlib

        manifest = {
            "generator": Path(__file__).name,
            "documentation": "docs/benchmark_confidence_intervals.md",
            "scores_root": scores_root.as_posix(),
            "confidence_level": 0.95,
            "rho_ci_method": FISHER_METHOD,
            "rho_bootstrap_ci_method": ("percentile bootstrap over individuals (sensitivity; "
                                        "fresh generator per comparison)"),
            "delta_ci_method": BOOTSTRAP_METHOD + " (fresh generator per comparison)",
            "bootstrap_replicates": reps, "seed": seed,
            "undefined_bootstrap_replicates": {k: v for k, v in undefined.items() if v},
            "multiple_comparison_adjustment": "none",
            "software": {"numpy": np.__version__, "pandas": pd.__version__,
                         "matplotlib": matplotlib.__version__},
            "inputs_sha256": dict(sorted(inputs.items())),
            "outputs_sha256": {name: _sha256(stage / name) for name in sorted(files)},
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        if output.exists():
            shutil.rmtree(output)
        stage.rename(output)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--scores-root", type=Path, default=Path("results/scores"))
    parser.add_argument("--output", type=Path, default=Path("results/thesis_figures"))
    parser.add_argument("--bootstrap", type=int, default=10_000, help="Bootstrap replicates")
    parser.add_argument("--seed", type=int, default=20261207, help="Bootstrap random seed")
    parser.add_argument("--replace", action="store_true",
                        help="Regenerate an output directory previously written by this script")
    args = parser.parse_args()
    manifest = run(args.scores_root, args.output, args.bootstrap, args.seed, args.replace)
    print(f"Wrote {len(manifest['outputs_sha256'])} files to {args.output}")


if __name__ == "__main__":
    main()
