"""Strongest-SNP baseline: what does combining SNPs add to agreement?

For every benchmarked trait and domain, the retained SNPs are ordered by their discovery
GWAS p-value (smallest first; ties by canonical variant key). A score built from only the
first ``k`` SNPs, with the same signed GWAS weights and the same mean imputation as the
pipeline's weighted score, is compared with the published polygenic score. ``k = 1`` is the
strongest single SNP; ``k = all`` is the pipeline's GWAS-weighted score.

Per-person dosages are recovered exactly from Step 13's ``locus_contributions.tsv``: each
contribution is ``(w / sd_w - e / sd_e) x (dosage - mean dosage)`` with the frozen weights and
reference standard deviations from ``standardization.json``. Every recovered dosage must be a
genotype (0, 1, 2) or the frozen imputation dosage, and the recovered full score must
reproduce the pipeline's weighted score, so no PLINK run is needed.

Standalone post-processing: reads finished outputs under ``results/scores`` and never writes
there. It publishes a new directory (default ``results/scoring_comparison``) containing

- ``lead_snp_baseline.tsv``: one row per comparison: the strongest SNP, its p-value, its
  Spearman rho, the full weighted rho, and full minus lead with a paired-bootstrap 95% CI;
- ``top_k_agreement.tsv``: Spearman rho by number of SNPs, with Fisher-z 95% CIs;
- ``top_k_agreement.pdf/.png``: rho against the number of SNPs, one panel per comparison;
- ``manifest.json``: inputs, outputs, parameters and reproduction checks.

Usage::

    python scripts/scoring_comparison.py [--scores-root results/scores]
        [--output results/scoring_comparison] [--bootstrap 10000] [--seed 20261207] [--replace]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import shutil
import tempfile
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pandas as pd

_FIGURES = Path(__file__).with_name("thesis_figures.py")
_spec = importlib.util.spec_from_file_location("thesis_figures", _FIGURES)
figures = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figures)

TOP_K = (1, 2, 3, 5, 10, 20, 30)
COLOR = figures.METHOD_STYLE["weighted"][0]
DOSAGE_TOLERANCE = 1e-6
ORIENTATION_TOLERANCE = 1e-6
SCORE_DECIMALS = 12
# PLINK prints score sums to 6 significant digits. Rounding can merge two near-equal sums into a
# tie (seen once, for actinic keratosis), so the pipeline's rho and the exact-sum rho may differ
# slightly. The table reports the pipeline's rho for the full panel.
PLINK_RTOL = 5e-6
RHO_TOLERANCE = 1e-4
LEAD_FIELDS = (
    "trait", "primary_domain", "published_pgs", "benchmark_path", "retained_snps", "sample_count",
    "lead_snp", "lead_variant_key", "lead_discovery_pvalue", "lead_discovery_pvalue_display",
    "lead_pvalue_ties", "lead_counted_allele",
    "lead_gwas_weight", "lead_counted_allele_frequency", "lead_status", "lead_rho", "lead_ci_low",
    "lead_ci_high", "lead_bootstrap_low", "lead_bootstrap_high", "full_weighted_rho", "full_ci_low",
    "full_ci_high", "full_bootstrap_low", "full_bootstrap_high", "full_minus_lead",
    "delta_ci_low", "delta_ci_high",
)


# --------------------------------------------------------------------------- panel

def _pvalue(text: str, label: str) -> Decimal:
    """Discovery p-values at full precision (some underflow a float, e.g. 2E-1360)."""
    try:
        value = Decimal(text)
    except InvalidOperation as error:
        raise ValueError(f"{label}: invalid discovery p-value {text!r}") from error
    if not value.is_finite() or not 0 <= value <= 1:
        raise ValueError(f"{label}: invalid discovery p-value {text!r}")
    return value


def order_by_pvalue(variants: pd.DataFrame, label: str) -> pd.DataFrame:
    """Retained SNPs ordered by discovery p-value, then canonical variant key."""
    variants = variants.copy()
    variants["_p"] = [_pvalue(v, f"{label} / {snp}") for v, snp in zip(variants["discovery_pvalue"],
                                                                        variants["SNP"])]
    if variants["variant_key"].duplicated().any():
        raise ValueError(f"{label}: duplicate variant keys among retained SNPs")
    order = sorted(range(len(variants)),
                   key=lambda i: (variants["_p"].iloc[i], variants["variant_key"].iloc[i]))
    return variants.iloc[order].reset_index(drop=True)


def recover_dosages(contributions: pd.DataFrame, loci: dict, parameters: dict, label: str) -> pd.DataFrame:
    """People x SNP counted-allele dosages from Step 13 locus contributions."""
    table = contributions.pivot(index=["FID", "IID"], columns="SNP", values="delta_z_contribution")
    if table.isna().any().any() or set(table.columns) != set(loci):
        raise ValueError(f"{label}: locus contributions do not cover every person and SNP")
    sd_w, sd_e = parameters["weighted"]["sd"], parameters["equal"]["sd"]
    dosages = {}
    for snp, locus in loci.items():
        coefficient = locus["weighted_weight"] / sd_w - locus["equal_weight"] / sd_e
        if abs(coefficient) < 1e-9:
            raise ValueError(f"{label} / {snp}: contribution does not identify the dosage")
        values = table[snp].to_numpy(float) / coefficient + locus["gbar"]
        allowed = np.array([0.0, 1.0, 2.0, locus["imputation_dosage"]])
        nearest = allowed[np.abs(values[:, None] - allowed[None, :]).argmin(axis=1)]
        if np.abs(values - nearest).max() > DOSAGE_TOLERANCE:
            raise ValueError(f"{label} / {snp}: recovered dosages are not genotypes or the imputation dosage")
        dosages[snp] = nearest
    return pd.DataFrame(dosages, index=table.index)


def load_panel(root: Path, trait_folder: str, domain: str, inputs: dict[str, str]):
    """Ordered SNPs, their weights and recovered dosages for one Step 13 model."""
    folder = root / trait_folder / "13_standardized"
    label = f"{trait_folder} / {domain}"
    variants = figures._read(folder / "eligible_variants.tsv", inputs, root, text=True)
    variants = variants[variants["primary_domain"] == domain]
    if variants.empty or variants["model_id"].nunique() != 1:
        raise ValueError(f"{label}: expected one Step 13 model with retained SNPs")
    model_id = variants["model_id"].iloc[0]
    path = folder / "standardization.json"
    inputs[path.relative_to(root).as_posix()] = figures._sha256(path)
    model = json.loads(path.read_text())["models"][model_id]
    if model["primary_domain"] != domain or model["status"] != "standardized":
        raise ValueError(f"{label}: Step 13 model {model_id} is not a standardized {domain} model")
    loci = {locus["SNP"]: locus for locus in model["loci"]}
    if set(loci) != set(variants["SNP"]):
        raise ValueError(f"{label}: standardization loci differ from the retained SNPs")
    path = folder / "locus_contributions.tsv"
    inputs[path.relative_to(root).as_posix()] = figures._sha256(path)
    contributions = pd.read_csv(path, sep="\t", dtype={"FID": str, "IID": str, "model_id": str})
    contributions = contributions[(contributions["primary_domain"] == domain)
                                  & (contributions["model_id"] == model_id)]
    dosages = recover_dosages(contributions, loci, model["parameters"], label)
    ordered = order_by_pvalue(variants, label)
    for snp, weight in zip(ordered["SNP"], ordered["weighted_weight"]):
        if float(weight) != loci[snp]["weighted_weight"]:
            raise ValueError(f"{label} / {snp}: retained weight differs from the frozen model")
    # The recovered full score must equal Step 12's PLINK sums to PLINK's printed precision.
    path = folder / "individual_scores.tsv"
    inputs[path.relative_to(root).as_posix()] = figures._sha256(path)
    raw = pd.read_csv(path, sep="\t", dtype={"FID": str, "IID": str, "model_id": str})
    raw = raw[(raw["primary_domain"] == domain) & (raw["model_id"] == model_id)]
    raw = raw.set_index(["FID", "IID"])["weighted_raw"].reindex(dosages.index).to_numpy(float)
    full = prefix_scores(ordered, loci, dosages, [len(ordered)])[len(ordered)]
    if not np.allclose(full, raw, rtol=PLINK_RTOL, atol=1e-12):
        raise ValueError(f"{label}: recovered dosages do not reproduce the Step 12 weighted sums")
    return ordered, loci, dosages


def prefix_scores(ordered: pd.DataFrame, loci: dict, dosages: pd.DataFrame, ks) -> dict[int, np.ndarray]:
    """Weighted scores from the first k SNPs.

    Sums are rounded to ``SCORE_DECIMALS`` so that genotype combinations with equal exact sums
    stay tied (floating-point noise of ~1e-18 would otherwise split them and change ranks).
    """
    snps = list(ordered["SNP"])
    matrix = dosages[snps].to_numpy(float)
    weights = np.array([loci[snp]["weighted_weight"] for snp in snps])
    return {k: np.round((matrix[:, :k] * weights[:k]).sum(axis=1), SCORE_DECIMALS) for k in ks}


def display_pvalue(value: Decimal) -> str:
    """Two significant figures for reading (e.g. 3.4e-54, 0.049).

    Formatted from the exact decimal, so p-values beyond float range still print. The exact
    source text stays in its own column; ordering and ties always use that. Values below 0.001
    use scientific notation (Decimal's ``g`` format would print 5.9e-6 as 0.0000059).
    """
    if value and value.adjusted() < -3:
        return format(value, ".1e")
    return format(value, ".2g")


def _ks(n: int) -> list[int]:
    return sorted({k for k in TOP_K if k < n} | {n})


# --------------------------------------------------------------------------- analysis

def _orientation(full: np.ndarray, benchmark_weighted: np.ndarray, label: str) -> int:
    r = float(np.corrcoef(full, benchmark_weighted)[0, 1])
    if abs(abs(r) - 1) > ORIENTATION_TOLERANCE:
        raise ValueError(f"{label}: recovered weighted score does not reproduce the benchmark input (r={r})")
    return 1 if r > 0 else -1


def _rho(score: np.ndarray, published: np.ndarray) -> tuple[float, str]:
    if np.unique(score).size < 2:
        return math.nan, "constant_score"
    return figures.spearman(score, published), "defined"


def analyse(root: Path, reps: int, seed: int, inputs: dict[str, str]):
    summary = figures._read(root / "benchmark_summary.tsv", inputs, root, text=True)
    lead_rows, curve_rows, checks = [], [], {}
    for (path, domain), group in summary.groupby(["benchmark_path", "primary_domain"], sort=False):
        group = group[group["status"] == "defined"].set_index("method")
        if "weighted" not in group.index:
            continue
        label = f"{path} / {domain}"
        trait_folder = Path(path).parts[0]
        score_id = group["published_pgs"].iloc[0]
        benchmark = figures._read(root / path / "individual_scores.tsv", inputs, root)
        published = benchmark[figures._published_column(benchmark, score_id)].to_numpy(float)
        weighted = benchmark[figures._study_column(benchmark, "weighted", domain)].to_numpy(float)

        ordered, loci, dosages = load_panel(root, trait_folder, domain, inputs)
        dosages = benchmark[["FID", "IID"]].merge(dosages.reset_index(), on=["FID", "IID"], how="left",
                                                  validate="1:1").set_index(["FID", "IID"])
        if dosages.isna().any().any():
            raise ValueError(f"{label}: locus contributions lack benchmark participants")
        n_snps = len(ordered)
        ks = _ks(n_snps)
        scores = prefix_scores(ordered, loci, dosages, ks)
        sign = _orientation(scores[n_snps], weighted, label)
        scores = {k: sign * v for k, v in scores.items()}

        full_rho = figures.spearman(weighted, published)
        pipeline_rho = float(group.at["weighted", "spearman_rho"])
        recovered_rho = figures.spearman(scores[n_snps], published)
        if abs(full_rho - pipeline_rho) > 1e-12 or abs(recovered_rho - pipeline_rho) > RHO_TOLERANCE:
            raise ValueError(f"{label}: recovered weighted rho {recovered_rho} differs from {pipeline_rho}")
        checks[label] = {"pipeline_weighted_rho": pipeline_rho,
                         "recovered_weighted_rho_difference": recovered_rho - pipeline_rho}
        # The pipeline's own weighted score is the full panel; prefixes use recovered dosages.
        scores[n_snps] = weighted

        n = len(published)
        info = {"trait": group["trait"].iloc[0], "primary_domain": domain, "published_pgs": score_id,
                "benchmark_path": path, "retained_snps": n_snps, "sample_count": n}
        for k in ks:
            rho, status = _rho(scores[k], published)
            low, high = figures.fisher_ci(rho, n)
            curve_rows.append({**info, "snps_in_score": k, "added_snp": ordered["SNP"].iloc[k - 1],
                               "added_discovery_pvalue": ordered["discovery_pvalue"].iloc[k - 1],
                               "added_discovery_pvalue_display": display_pvalue(ordered["_p"].iloc[k - 1]),
                               "status": status, "spearman_rho": rho, "rho_ci_low": low, "rho_ci_high": high})

        lead = ordered.iloc[0]
        lead_rho, lead_status = _rho(scores[1], published)
        lead_low, lead_high = figures.fisher_ci(lead_rho, n)
        full_low, full_high = figures.fisher_ci(full_rho, n)
        # A fresh generator per comparison: intervals do not depend on which other traits are run.
        draws = figures.bootstrap_spearman(published, {"lead": scores[1], "full": weighted}, reps,
                                           np.random.default_rng(seed))
        d_low, d_high = figures.percentile_ci(draws["full"] - draws["lead"])
        # Percentile intervals from the same resamples. A one-SNP score has only three or four
        # distinct values, so these do not rely on the Fisher-z approximation.
        lead_boot = figures.percentile_ci(draws["lead"])
        full_boot = figures.percentile_ci(draws["full"])
        lead_rows.append({
            **info, "lead_snp": lead["SNP"], "lead_variant_key": lead["variant_key"],
            "lead_discovery_pvalue": lead["discovery_pvalue"],
            "lead_discovery_pvalue_display": display_pvalue(lead["_p"]),
            "lead_pvalue_ties": int((ordered["_p"] == lead["_p"]).sum()) - 1,
            "lead_counted_allele": lead["counted_allele"], "lead_gwas_weight": float(lead["weighted_weight"]),
            "lead_counted_allele_frequency": loci[lead["SNP"]]["imputation_dosage"] / 2,
            "lead_status": lead_status, "lead_rho": lead_rho, "lead_ci_low": lead_low,
            "lead_ci_high": lead_high,
            "lead_bootstrap_low": lead_boot[0], "lead_bootstrap_high": lead_boot[1],
            "full_weighted_rho": full_rho, "full_ci_low": full_low, "full_ci_high": full_high,
            "full_bootstrap_low": full_boot[0], "full_bootstrap_high": full_boot[1],
            "full_minus_lead": full_rho - lead_rho,
            "delta_ci_low": d_low, "delta_ci_high": d_high,
        })
    if not lead_rows:
        raise ValueError("No benchmark has a defined weighted score")
    return pd.DataFrame(lead_rows, columns=LEAD_FIELDS), pd.DataFrame(curve_rows), checks


# --------------------------------------------------------------------------- figure

def plot(curve: pd.DataFrame, output: Path) -> list[str]:
    """Small multiples: rho against the number of SNPs (log axis), one panel per comparison.

    Every panel shares one y-axis so levels compare across traits. The band is the
    Fisher-z 95% CI; the last point is the pipeline's GWAS-weighted score.
    """
    from matplotlib.figure import Figure
    from matplotlib.ticker import FixedLocator, NullLocator

    groups = [g.sort_values("snps_in_score") for _, g in curve.groupby(["benchmark_path", "primary_domain"],
                                                                       sort=False)]
    groups.sort(key=lambda g: -g["spearman_rho"].iloc[-1])
    low = min(-0.15, float(np.nanmin(curve["rho_ci_low"])) - 0.02)
    high = max(0.15, float(np.nanmax(curve["rho_ci_high"])) + 0.02)
    columns = 3
    rows = math.ceil(len(groups) / columns)
    fig = Figure(figsize=(7.2, 1.8 * rows + 0.6), layout="constrained")
    axes = fig.subplots(rows, columns, squeeze=False, sharey=True)
    for ax, group in zip(axes.flat, groups):
        first = group.iloc[0]
        x = group["snps_in_score"].to_numpy(float)
        ax.axhline(0, color=figures.SECONDARY_INK, linewidth=0.9, zorder=1)
        if len(x) > 1:
            ax.fill_between(x, group["rho_ci_low"], group["rho_ci_high"], color=COLOR, alpha=0.18,
                            linewidth=0, zorder=1)
        ax.plot(x, group["spearman_rho"], color=COLOR, linewidth=2, marker="o", markersize=4.5,
                markeredgecolor="white", markeredgewidth=1, zorder=3)
        ax.set_xscale("log")
        ax.set_xlim(0.8, max(x.max(), 2) * 1.25)
        ticks = [k for k in (1, 2, 5, 10, 20, 40) if k < x.max() * 0.8] + [int(x.max())]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([str(t) for t in ticks], fontsize=7)
        ax.set_ylim(low, high)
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
    fig.supxlabel("SNPs in the score, strongest discovery p-value first (last point = all retained SNPs)",
                  fontsize=8)
    fig.supylabel("Spearman ρ with the published polygenic score (95% CI)", fontsize=8)
    return figures._save(fig, output, "top_k_agreement")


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
        manifest = output / "manifest.json"
        if not manifest.is_file() or json.loads(manifest.read_text())["generator"] != Path(__file__).name:
            raise ValueError(f"{output} was not written by this script; refusing to replace it")
    if reps < 1000:
        raise ValueError("Use at least 1000 bootstrap replicates")
    figures._style()
    inputs: dict[str, str] = {}
    lead, curve, checks = analyse(root, reps, seed, inputs)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".scoring-comparison-", dir=output.parent) as scratch:
        stage = Path(scratch) / "output"
        stage.mkdir()
        options = {"sep": "\t", "index": False, "lineterminator": "\n", "float_format": "%.6g"}
        lead.to_csv(stage / "lead_snp_baseline.tsv", **options)
        curve.to_csv(stage / "top_k_agreement.tsv", **options)
        files = ["lead_snp_baseline.tsv", "top_k_agreement.tsv", *plot(curve, stage)]
        import matplotlib

        manifest = {
            "generator": Path(__file__).name,
            "question": "Does combining the retained SNPs improve agreement with the published "
                        "polygenic score beyond the strongest single SNP?",
            "snp_order": "discovery GWAS p-value ascending (exact decimal), ties by canonical variant key",
            "score": "signed GWAS weight x counted-allele dosage, frozen mean imputation (as Step 12)",
            "dosage_source": "recovered from Step 13 locus_contributions.tsv and standardization.json",
            "top_k": list(TOP_K),
            "scores_root": scores_root.as_posix(),
            "rho_ci_method": figures.FISHER_METHOD,
            "lead_and_full_bootstrap_ci_method": figures.BOOTSTRAP_METHOD + " (same resamples as the delta)",
            "delta_ci_method": (figures.BOOTSTRAP_METHOD
                                + " (full minus lead; fresh generator per comparison)"),
            "bootstrap_replicates": reps, "seed": seed,
            "multiple_comparison_adjustment": "none",
            "reproduction_checks": checks,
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


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--scores-root", type=Path, default=Path("results/scores"))
    parser.add_argument("--output", type=Path, default=Path("results/scoring_comparison"))
    parser.add_argument("--bootstrap", type=int, default=10_000, help="Bootstrap replicates")
    parser.add_argument("--seed", type=int, default=20261207, help="Bootstrap random seed")
    parser.add_argument("--replace", action="store_true",
                        help="Regenerate an output directory previously written by this script")
    args = parser.parse_args()
    manifest = run(args.scores_root, args.output, args.bootstrap, args.seed, args.replace)
    print(f"Wrote {len(manifest['outputs_sha256'])} files to {args.output}")


if __name__ == "__main__":
    main()
