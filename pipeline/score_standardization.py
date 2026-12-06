"""Standardize paired raw scores against the frozen reference and report agreement."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, pstdev

import pandas as pd

from pipeline import config
from pipeline.ld_clumping import _run_plink
from pipeline.paired_scores import (
    BIOLOGICAL_WEIGHT_FIELDS,
    FREQUENCY_FILE,
    MODEL_FIELDS,
    SAMPLE_FILES,
    SCORE_FIELDS,
    _index,
    _model_key,
    _read_checkpoint,
    _reference_snapshots,
    _sample_id,
    _write_manifest,
)
from pipeline.score_eligibility import (
    SAMPLE_FIELDS,
    VARIANT_FIELDS,
    _dosages,
    _read_tsv,
    _sha,
    _snapshot,
    _tsv,
)
from pipeline.score_figures import write_figures

IDENTITY = ("analysis_id", "phenotype", "primary_domain", "model_id")
COUNTS = ("candidates", "verified", "qc_passing", "retained")
Z_FIELDS = ("weighted_z", "equal_z", "delta_z", "weighted_rank", "equal_rank", "rank_change")
CONTRIBUTION_FIELDS = (*IDENTITY, "FID", "IID", "SNP", "variant_key", "delta_z_contribution", "absolute_rank")
METHODS = ("weighted", "equal")
WEIGHT_FIELDS = ("variant_key", "counted_allele", "weighted_weight", "equal_weight")
VERSION = 1
Z_TOLERANCE = 1e-9
# PLINK's text scores and dosage export round values to significant digits.
# Reject a pair if its worst-case rounding allowance exceeds this many z units.
TEXT_ROUNDING = 5e-6
MAX_Z_ROUNDING = 1e-3


def _sealed_file(folder, manifest, name):
    path = folder / name
    if path.is_symlink() or not path.resolve().is_relative_to(folder):
        raise ValueError(f"Invalid checkpoint path: {path}")
    raw = path.read_bytes()
    if _sha(raw) != manifest["outputs_sha256"].get(name):
        raise ValueError(f"{path}: file fingerprint differs from its manifest")
    return raw


def _digest(value):
    return _sha(json.dumps(value, sort_keys=True, allow_nan=False).encode())


def _json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def _separate(destination, *inputs):
    if any(destination.is_relative_to(path) or path.is_relative_to(destination) for path in inputs):
        raise ValueError("Step 13 requires separate, non-nested checkpoint and output directories")


def _group(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[_model_key(row)].append(row)
    return groups


def _stage_counts(audit, summaries, models):
    groups = _group(audit)
    if groups.keys() - summaries.keys():
        raise ValueError("Step 11 audit contains models absent from the model summary")
    counts = []
    for key, summary in sorted(summaries.items()):
        rows = groups[key]
        _index(rows, lambda row: row["SNP"], key)
        if any(
            row["verified"] not in {"0", "1"} or row["qc_pass"] not in {"0", "1"}
            or row["qc_pass"] > row["verified"] or row["phenotype"] != summary["phenotype"]
            or (row["reason"] == "retained" and row["qc_pass"] != "1")
            for row in rows
        ):
            raise ValueError(f"Invalid eligibility stage flags for {key}")
        retained = {row["SNP"] for row in rows if row["reason"] == "retained"}
        values = (len(rows), sum(int(row["verified"]) for row in rows),
                  sum(int(row["qc_pass"]) for row in rows), len(retained))
        if retained != models[key][1].keys() or values != tuple(int(summary[name]) for name in COUNTS):
            raise ValueError(f"Step 11 stage counts disagree with the eligibility audit for {key}")
        counts.append({**summary, **dict(zip(COUNTS, values))})
    return counts


def _rows_by_model(raw_rows, summaries, models, selected):
    groups = _group(raw_rows)
    if groups.keys() - summaries.keys():
        raise ValueError("Step 12 scores contain an unknown model")
    for key, summary in summaries.items():
        variants = models[key][1]
        size = len(variants)
        rows = _index(groups[key], _sample_id, key)
        if rows.keys() != (selected if size else set()):
            raise ValueError(f"Step 12 score sample IDs differ from the frozen sample list for {key}")
        for row in rows.values():
            observed, imputed = int(row["observed_loci"]), int(row["imputed_loci"])
            coverage = ("complete" if imputed == 0 else "fully_imputed" if imputed == size
                        else "partially_imputed")
            if (
                row["model_id"] != summary["model_id"] or row["phenotype"] != summary["phenotype"]
                or int(row["eligible_loci"]) != size
                or min(observed, imputed) < 0 or observed + imputed != size
                or row["coverage_status"] != coverage
                or not all(math.isfinite(float(row[f"{method}_raw"])) for method in METHODS)
            ):
                raise ValueError(f"Invalid Step 12 score or coverage for {key}, sample {_sample_id(row)}")
        groups[key] = [rows[sample] for sample in sorted(rows)]
    return groups


def _parameters(rows, reference, methods=METHODS):
    subset = [row for row in rows if _sample_id(row) in reference]
    if len(subset) != len(reference) or len(reference) < 2:
        raise ValueError("Calibration requires exactly the frozen reference IDs and at least two people")
    parameters = {}
    for method in methods:
        values = [float(row[f"{method}_raw"]) for row in subset]
        parameters[method] = {"mean": mean(values), "sd": pstdev(values)}
    return parameters


def _standardize(raw, parameters):
    return (raw - parameters["mean"]) / parameters["sd"]


def _dosage_rows(variants, rows, reference, ref_dosages):
    """Align exported REF dosages to counted alleles and apply the frozen imputation."""
    loci = []
    for snp, variant in sorted(variants.items()):
        loci.append({
            "SNP": snp, "variant_key": variant["variant_key"], "counted_allele": variant["counted_allele"],
            "weighted_weight": float(variant["weighted_weight"]),
            "equal_weight": float(variant["equal_weight"]),
            "imputation_dosage": 2 * float(variant["effect_allele_frequency_in_R"]),
        })
    dosages = {}
    for row in rows:
        sample = _sample_id(row)
        original = ref_dosages[sample]
        values, missing = [], 0
        for locus in loci:
            snp = locus["SNP"]
            value = original[snp]
            if value is None:
                missing += 1
                value = locus["imputation_dosage"]
            elif locus["counted_allele"] != variants[snp]["ref"]:
                value = 2 - value
            values.append(value)
        if missing != int(row["imputed_loci"]):
            raise ValueError(f"Exported dosages disagree with Step 12 coverage for sample {sample}")
        dosages[sample] = values
    for index, locus in enumerate(loci):
        locus["gbar"] = mean(dosages[sample][index] for sample in sorted(reference))
        if not math.isclose(locus["gbar"], locus["imputation_dosage"], rel_tol=0, abs_tol=TEXT_ROUNDING):
            raise ValueError(f"Exported reference dosage mean differs from Step 11 for {locus['SNP']}")
    return loci, dosages


def _rounding_bound(rows, weights, method):
    size = math.fsum(abs(w) for w in weights)
    scale = max(abs(float(row[f"{method}_raw"])) for row in rows)
    # Allow for both rounded PLINK text streams and floating-point arithmetic.
    return TEXT_ROUNDING * (size + scale) + 16 * math.ulp(size + scale)


def _compare_scores(rows, parameters, reference, loci, dosages):
    if any(not math.isfinite(params["sd"]) or params["sd"] <= 0 for params in parameters.values()):
        return "zero_or_nonfinite_reference_sd", None, []

    weights = {method: [locus[f"{method}_weight"] for locus in loci] for method in METHODS}
    bounds = {method: _rounding_bound(rows, weights[method], method) for method in METHODS}
    tolerance = math.fsum(bounds[m] / parameters[m]["sd"] for m in METHODS) + Z_TOLERANCE
    if tolerance > MAX_Z_ROUNDING:
        return "insufficient_numeric_precision", tolerance, []

    contributions = []
    for row in rows:
        dosage = dosages[_sample_id(row)]
        for method in METHODS:
            raw = float(row[f"{method}_raw"])
            reproduced = math.fsum(w * d for w, d in zip(weights[method], dosage))
            if not math.isclose(reproduced, raw, rel_tol=0, abs_tol=bounds[method]):
                raise ValueError(f"Reconstructed {method} score differs from Step 12 for {_sample_id(row)}")
            row[f"{method}_z"] = _standardize(raw, parameters[method])
        row["delta_z"] = row["weighted_z"] - row["equal_z"]
        terms = [
            (locus["weighted_weight"] / parameters["weighted"]["sd"]
             - locus["equal_weight"] / parameters["equal"]["sd"]) * (value - locus["gbar"])
            for locus, value in zip(loci, dosage)
        ]
        if not math.isclose(math.fsum(terms), row["delta_z"], rel_tol=0, abs_tol=tolerance):
            raise ValueError(f"Locus contributions do not reconcile for {_sample_id(row)}")
        for rank, i in enumerate(sorted(range(len(loci)), key=lambda i: (-abs(terms[i]), i)), 1):
            contributions.append({
                **row, **loci[i], "delta_z_contribution": terms[i], "absolute_rank": rank,
            })
    for method in METHODS:
        values = [row[f"{method}_z"] for row in rows if _sample_id(row) in reference]
        if (
            any(not math.isfinite(row[f"{method}_z"]) for row in rows)
            or abs(mean(values)) > Z_TOLERANCE or abs(pstdev(values) - 1) > Z_TOLERANCE
        ):
            return "reference_standardization_check_failed", tolerance, []
    return "standardized", tolerance, contributions


def _standardize_biological(rows, reference, loci, dosages, weights):
    if weights.keys() != {locus["SNP"] for locus in loci}:
        raise ValueError("Biological weight table differs from the eligible SNPs")
    coefficients, multipliers = [], set()
    for locus in loci:
        source = weights[locus["SNP"]]
        if locus["counted_allele"] != source["COUNTED_ALLELE"]:
            raise ValueError(f"Biological weight allele differs for {locus['SNP']}")
        weight = float(source["BIOLOGICAL_WEIGHT"])
        coefficients.append(weight)
        multipliers.add(float(source["BIOLOGICAL_MULTIPLIER"]))
        locus["biological_weight"] = weight
    parameters = _parameters(rows, reference, ("biological",))["biological"]
    if parameters["sd"] <= 0 or not math.isfinite(parameters["sd"]):
        return "undefined_reference_sd", None
    bound = _rounding_bound(rows, coefficients, "biological")
    if bound / parameters["sd"] > MAX_Z_ROUNDING:
        return "insufficient_numeric_precision", None
    for row in rows:
        value = float(row["biological_raw"])
        calculated = math.fsum(w * d for w, d in zip(coefficients, dosages[_sample_id(row)]))
        if not math.isclose(calculated, value, rel_tol=0, abs_tol=bound):
            raise ValueError(f"Reconstructed biological score differs from Step 12 for {_sample_id(row)}")
        # A uniform multiplier cancels in standardization. Preserve ties across PLINK rounding.
        row["biological_z"] = (row["weighted_z"] if len(multipliers) == 1
                               else _standardize(value, parameters))
    values = [row["biological_z"] for row in rows if _sample_id(row) in reference]
    if abs(mean(values)) > Z_TOLERANCE or abs(pstdev(values) - 1) > Z_TOLERANCE:
        raise ValueError("Biological score failed reference standardization")
    return "standardized", parameters


def _sensitivity(rows):
    frame = pd.DataFrame(rows)
    columns = ["weighted_z", "equal_z"]
    scores = frame[columns]
    ranks = scores.rank(method="average", ascending=False)
    differences = scores["weighted_z"] - scores["equal_z"]
    for row, (weighted, equal) in zip(rows, ranks.itertuples(index=False, name=None)):
        row.update(weighted_rank=weighted, equal_rank=equal, rank_change=weighted - equal)
    result = {
        "rank_changed_count": sum(row["rank_change"] != 0 for row in rows),
        "max_absolute_rank_change": max(abs(row["rank_change"]) for row in rows),
        "mean_absolute_delta_z": differences.abs().mean(),
        "max_absolute_delta_z": differences.abs().max(),
    }
    for label, data in (("pearson", scores), ("spearman", ranks)):
        value = data.corr().iloc[0, 1]
        result[label] = float(value) if math.isfinite(value) else None
    for column in ("weighted_raw", "equal_raw", *columns, "delta_z"):
        values = frame[column].astype(float)
        quantiles = values.quantile([0.25, 0.5, 0.75])
        result.update({f"{column}_{name}": value for name, value in zip(
            ("min", "q1", "median", "q3", "max", "mean", "sd"),
            (values.min(), *quantiles, values.max(), mean(values), pstdev(values)),
        )})
    return result


def apply_frozen_calibration(model, counted_dosages):
    """Score one later sample from harmonized (canonical key, counted allele) dosages.

    Provide every model locus. Use None for a missing call at an available locus.
    The caller must verify genotype identities and harmonization before calling.
    """
    if model.get("status") != "standardized" or model.get("model_version") != VERSION:
        raise ValueError("Expected a completed Step 13 model")
    content = {key: value for key, value in model.items() if key != "model_sha256"}
    if _digest(content) != model.get("model_sha256"):
        raise ValueError("Frozen model fingerprint does not match")
    required = {(locus["variant_key"], locus["counted_allele"]) for locus in model["loci"]}
    if required - counted_dosages.keys():
        raise ValueError("Missing required loci or mismatched counted alleles in the later batch")
    values = []
    for locus in model["loci"]:
        dosage = counted_dosages[locus["variant_key"], locus["counted_allele"]]
        if dosage is None:
            dosage = locus["imputation_dosage"]
        if not math.isfinite(dosage) or not 0 <= dosage <= 2:
            raise ValueError(f"Invalid counted dosage at {locus['variant_key']}")
        values.append(dosage)
    result = {}
    for method in model["parameters"]:
        raw = math.fsum(locus[f"{method}_weight"] * value for locus, value in zip(model["loci"], values))
        result[f"{method}_raw"] = raw
        result[f"{method}_z"] = _standardize(raw, model["parameters"][method])
    return result


def _composition(rows):
    return [
        dict(zip(("superpopulation", "population", "pedigree_founder", "count"), (*key, count)))
        for key, count in sorted(Counter(
            (row["SuperPop"], row["Population"], row["founder"]) for row in rows
        ).items())
    ]


def run_score_standardization(scores: Path, output: Path, eligibility: Path | None = None) -> dict:
    """Verify both upstream checkpoints and publish the calibration, audits and figures."""
    scores = scores.resolve(strict=True)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new Step 13 output directory: {output}")
    output = output.resolve()
    _separate(output, scores)
    score_manifest = (scores / "manifest.json").read_bytes()
    raw = json.loads(score_manifest)
    if raw["status"] not in {"raw_scores_complete", "no_eligible_models"}:
        raise ValueError("Step 13 requires a completed Step 12 checkpoint or an empty-model audit")

    eligibility = (eligibility or Path(raw["step11_manifest_path"]).parent).resolve(strict=True)
    _separate(output, eligibility)
    upstream, upstream_hash, snapshots, selected, models, pool, _ = _read_checkpoint(eligibility)
    if (
        upstream_hash != raw["step11_manifest_sha256"]
        or raw["step11_inputs_sha256"] != {name: _sha(data) for name, data in snapshots.items()}
        or upstream["reference"] != raw["reference"]
        or raw["step11_status"] != upstream["status"]
        or bool(pool) != (raw["status"] == "raw_scores_complete")
    ):
        raise ValueError("Step 11 checkpoint differs from the one used by Step 12")
    sample_tables = {}
    for name in SAMPLE_FILES:
        if _sealed_file(scores, raw, name) != snapshots[name]:
            raise ValueError(f"Step 12 {name} differs from Step 11")
        sample_tables[name] = _read_tsv(snapshots[name], eligibility / name, SAMPLE_FIELDS)
    reference = {_sample_id(row) for row in sample_tables["reference_samples.tsv"]}
    if (len(selected), len(reference)) != (raw["scoring_count"], raw["reference_count"]):
        raise ValueError("Step 12 sample counts disagree with the frozen sample lists")

    def score_table(name, fields):
        return _read_tsv(_sealed_file(scores, raw, name), scores / name, fields)

    summaries = _index(score_table("model_summary.tsv", (*MODEL_FIELDS, "model_id", "scoring_status")),
                       _model_key, "Step 12 model summary")
    if summaries.keys() != models.keys():
        raise ValueError("Step 12 model membership differs from Step 11")
    for key, (summary, variants) in models.items():
        prior = summaries[key]
        expected_id = Path(summary["model_file"]).stem if variants else ""
        if (
            any(prior[field] != summary[field] for field in MODEL_FIELDS)
            or prior["model_id"] != expected_id
            or prior["scoring_status"] != ("scored" if variants else "skipped_empty")
        ):
            raise ValueError(f"Step 12 model summary differs from Step 11 for {key}")
    biological = raw.get("biological")
    score_fields = (*SCORE_FIELDS, "biological_raw") if biological else SCORE_FIELDS
    z_fields = (*Z_FIELDS, "biological_z") if biological else Z_FIELDS
    rows = score_table("individual_scores.tsv", score_fields) if pool else []
    if biological and any(not math.isfinite(float(row["biological_raw"])) for row in rows):
        raise ValueError("Step 12 biological scores must be finite")
    if len(rows) != raw["individual_score_rows"]:
        raise ValueError("Step 12 row count differs from the manifest")
    groups = _rows_by_model(rows, summaries, models, selected)

    audited_files = {
        name: _sealed_file(eligibility, upstream, name)
        for name in ("eligibility_audit.tsv", "sample_qc_audit.tsv", "residual_ld.tsv")
    }
    name = "eligibility_audit.tsv"
    audited = _read_tsv(audited_files[name], eligibility / name,
                        (*IDENTITY[:3], "SNP", "verified", "qc_pass", "reason"))
    selection = _stage_counts(audited, _index(
        _read_tsv(snapshots["model_summary.tsv"], eligibility / "model_summary.tsv",
                  (*MODEL_FIELDS, *COUNTS)), _model_key, "Step 11 model summary"
    ), models)

    output.parent.mkdir(parents=True, exist_ok=True)
    command, plink_version = None, None
    with tempfile.TemporaryDirectory(prefix=".phase-e-", dir=output.parent) as scratch:
        work = Path(scratch)
        stage = work / "checkpoint"
        stage.mkdir()
        if pool:
            paths = _reference_snapshots(upstream["reference"], pool, upstream["settings"]["reference_build"])
            plink = shutil.which(config.PLINK2_EXECUTABLE)
            if plink is None:
                raise RuntimeError(f"PLINK 2 executable not found: {config.PLINK2_EXECUTABLE}")
            plink_version = _run_plink([plink, "--version"]).stdout.strip()
            if not plink_version.startswith("PLINK v2"):
                raise RuntimeError(f"Expected PLINK 2, detected: {plink_version}")
            ref_dosages, command = _dosages(work, {ext: entry[0] for ext, entry in paths.items()},
                                            pool, selected, plink)
            if any(_snapshot(path) != (path, identity) for path, identity in paths.values()):
                raise RuntimeError("Reference files changed during Step 13")

        results, comparisons, contributions, eligible, calibrations, plotted = [], [], [], [], {}, []
        genotype_hashes = {ext: entry["sha256"] for ext, entry in upstream["reference"].items()}
        for count in selection:
            key = _model_key(count)
            summary, variants = models[key]
            model_id = summaries[key]["model_id"]
            model_rows = groups[key]
            coverage = Counter(row["coverage_status"] for row in model_rows)
            comparison = {**count, "model_id": model_id, "standardization_status": "skipped_empty",
                          "sample_count": len(model_rows), "reference_count": len(reference),
                          **{f"{label}_count": coverage[label] for label in (
                              "complete", "partially_imputed", "fully_imputed"
                          )}, "correlation_status": "unavailable"}
            comparisons.append(comparison)
            if not variants:
                continue

            parameters = _parameters(model_rows, reference)
            loci, dosages = _dosage_rows(variants, model_rows, reference, ref_dosages)
            eligible.extend({**variants[locus["SNP"]], "model_id": model_id, "gbar": locus["gbar"]}
                            for locus in loci)
            status, tolerance, terms = _compare_scores(model_rows, parameters, reference, loci, dosages)
            comparison.update(standardization_status=status, contribution_tolerance=tolerance)
            if biological and status == "standardized":
                path = f"models/{model_id}/weights.tsv"
                weights = _index(score_table(path, ("ID", "COUNTED_ALLELE", *BIOLOGICAL_WEIGHT_FIELDS)),
                                 lambda row: row["ID"], path)
                biological_status, biological_parameters = _standardize_biological(
                    model_rows, reference, loci, dosages, weights,
                )
                comparison["biological_status"] = biological_status
                if biological_parameters is not None:
                    parameters["biological"] = biological_parameters
                    ranks = pd.DataFrame(model_rows)[["weighted_z", "biological_z"]].rank()
                    comparison["biological_vs_weighted_spearman"] = float(
                        ranks["weighted_z"].corr(ranks["biological_z"])
                    )
            model = {
                "status": status, "model_version": VERSION, "ddof": 0,
                "reference_count": len(reference), "reference_sha256": _sha(snapshots[SAMPLE_FILES[1]]),
                "eligible_set_sha256": _digest(sorted(locus["variant_key"] for locus in loci)),
                "counted_allele_weight_sha256": _digest([
                    [locus[field] for field in WEIGHT_FIELDS] for locus in loci
                ]),
                "genotype_sha256": genotype_hashes,
                "step11_settings_sha256": upstream["step11_settings_sha256"],
                "imputation_policy": raw["imputation"], "analysis": upstream["analyses"][key[0]],
                **{field: summary[field] for field in IDENTITY[:3]},
                "parameters": {method: {name: value if math.isfinite(value) else None
                                        for name, value in params.items()}
                               for method, params in parameters.items()},
                "loci": loci,
            }
            calibrations[model_id] = {**model, "model_sha256": _digest(model)}
            if status == "standardized":
                comparison.update(_sensitivity(model_rows))
                comparison["correlation_status"] = (
                    "defined" if all(comparison[key] is not None for key in ("pearson", "spearman"))
                    else "undefined"
                )
                plotted.append((comparison, model_rows))
                contributions.extend(terms)
                results.extend(model_rows)
            elif status == "zero_or_nonfinite_reference_sd":
                comparison["correlation_status"] = "undefined_reference_sd"

        for name, data in {**audited_files, **{name: snapshots[name] for name in (
            *SAMPLE_FILES, FREQUENCY_FILE,
        )}}.items():
            (stage / name).write_bytes(data)
        _tsv(stage / "snp_selection_counts.tsv", (*IDENTITY[:3], *COUNTS), selection)
        _tsv(stage / "eligible_variants.tsv", (*VARIANT_FIELDS, "model_id", "gbar"), eligible)
        _tsv(stage / "individual_scores.tsv", (*score_fields, *z_fields), results)
        base = ("analysis_id", "phenotype", "primary_domain", "model_id", *COUNTS, "status",
                "standardization_status", "sample_count", "reference_count", "complete_count",
                "partially_imputed_count", "fully_imputed_count", "correlation_status",
                "contribution_tolerance", "pearson", "spearman")
        extra = sorted({key for row in comparisons for key in row} - set(base) - {"model_file"})
        _tsv(stage / "sensitivity.tsv", (*base, *extra), comparisons)
        _tsv(stage / "locus_contributions.tsv", CONTRIBUTION_FIELDS, contributions)
        _json(stage / "standardization.json", {"model_version": VERSION, "models": calibrations})
        figures = write_figures(stage / "figures", selection, plotted)
        statuses = Counter(row["standardization_status"] for row in comparisons)
        if not plotted:
            status = "no_standardized_models"
        elif len(plotted) < len(calibrations):
            status = "standardization_partial"
        else:
            status = "standardization_complete"
        report = {
            "status": status, "model_status_counts": dict(statuses), "predictive_accuracy": "unevaluated",
            "reference_z_tolerance": Z_TOLERANCE, "max_contribution_rounding_tolerance": MAX_Z_ROUNDING,
            "rank_definition": "Descending z-score, with average ranks for ties",
            "reference_count": len(reference), "scoring_count": len(selected),
            "initial_scoring_count": upstream["initial_scoring_count"],
            "initial_reference_count": upstream["initial_reference_count"],
            "sample_composition": {name: _composition(table) for name, table in sample_tables.items()},
            "fully_imputed_score_pairs": sum(row["fully_imputed_count"] for row in comparisons
                                             if row["standardization_status"] == "standardized"),
            "variant_exclusion_counts": dict(Counter(
                row["reason"] for row in audited if row["reason"] != "retained"
            )),
            "ld_scope": {
                "sample_list": "reference_samples.tsv", "window_kb": upstream["settings"]["ld_window_kb"],
                "r2_threshold": upstream["settings"]["ld_r2"], "measure": upstream["ld_measure"],
            },
            "source_context": upstream["analyses"],
            "interpretation": [
                "Correlations describe agreement between methods on the frozen scoring samples.",
                "Population and pedigree labels come from the frozen reference metadata.",
                "Pedigree founder status does not establish genetic unrelatedness.",
                "Discovery effect estimates and source verification limit interpretation of each score.",
                "Single-SNP pairs with positive reference variance have matching standardized scores.",
                "Reports use a unique figure per discovery analysis when a phenotype has multiple analyses.",
            ],
        }
        _json(stage / "qc_report.txt", report)
        metadata = {
            "status": status, "step11_manifest_sha256": upstream_hash,
            "step12_manifest_sha256": _sha(score_manifest),
            "step11_checkpoint": str(eligibility), "step12_checkpoint": str(scores),
            "individual_score_rows": len(results), "model_status_counts": dict(statuses),
            "model_version": VERSION, "figures": figures, "dosage_export_command": command,
            "step12_plink_version": raw["plink_version"], "plink_version": plink_version,
        }
        if biological:
            metadata["biological"] = biological
        _write_manifest(stage, metadata)
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Use a new Step 13 output directory: {output}")
        stage.rename(output)
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores-input", type=Path, required=True)
    parser.add_argument("--eligibility-input", type=Path)
    parser.add_argument("--standardization-output", type=Path, required=True)
    args = parser.parse_args()
    result = run_score_standardization(args.scores_input, args.standardization_output, args.eligibility_input)
    print(f"Step 13 status: {result['status']}. See {args.standardization_output}.")
    if result["status"] == "no_standardized_models":
        parser.exit(1)


if __name__ == "__main__":
    main()
