"""Step 12: calculate paired raw genetic scores from a frozen Step 11 checkpoint."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path

from pipeline import config
from pipeline.ld_clumping import _run_plink
from pipeline.score_eligibility import (
    AUTOSOMES,
    BASES,
    VARIANT_FIELDS,
    Locus,
    _read_tsv,
    _scan_pvar,
    _sha,
    _snapshot,
    _tsv,
)
from pipeline.utils import sha256_file, split_genes

SAMPLE_FILES = ("selected_samples.tsv", "reference_samples.tsv")
FREQUENCY_FILE = "reference_frequencies.afreq"
FREQUENCY_FIELDS = ("#CHROM", "ID", "REF", "ALT", "ALT_FREQS", "OBS_CT")
MODEL_FIELDS = ("analysis_id", "phenotype", "primary_domain", "retained", "status", "model_file")
SCORE_FIELDS = (
    "analysis_id", "phenotype", "primary_domain", "model_id", "FID", "IID",
    "weighted_raw", "equal_raw", "eligible_loci", "observed_loci", "imputed_loci", "coverage_status",
)
BIOLOGICAL_INCREMENT = 0.10
BIOLOGICAL_WEIGHT_FIELDS = (
    "BIOLOGICAL_WEIGHT", "EQTL_SUPPORT", "PQTL_SUPPORT", "SKIN_EXPRESSION_SUPPORT", "BIOLOGICAL_MULTIPLIER",
)


def _index(rows, key_for, label):
    indexed = {}
    for row in rows:
        key = key_for(row)
        if key in indexed:
            raise ValueError(f"{label}: duplicate ID {key}")
        indexed[key] = row
    return indexed


def _sample_id(row):
    key = row.get("FID", "0"), row["IID"]
    if any(not value or any(char.isspace() for char in value) for value in key) or key[1] == "0":
        raise ValueError(f"Invalid sample ID {key}")
    return key


def _model_key(row):
    return row["analysis_id"], row["primary_domain"]


def _read_checkpoint(folder):
    manifest_path = folder / "upstream_manifest.json"
    raw_manifest = manifest_path.read_bytes()
    manifest = json.loads(raw_manifest)
    if manifest["status"] not in {
        "eligibility_complete", "empty_qc_pool", "insufficient_reference_samples", "no_eligible_variants",
    }:
        raise ValueError(f"Unknown Step 11 status in {manifest_path}")

    snapshots = {}

    def table(name, fields):
        path = folder / name
        if path.resolve().parent not in {folder, folder / "models"} or path.is_symlink():
            raise ValueError(f"Invalid Step 11 file path: {path}")
        raw = path.read_bytes()
        if _sha(raw) != manifest["outputs_sha256"].get(name):
            raise ValueError(f"{path}: file fingerprint differs from the Step 11 manifest")
        snapshots[name] = raw
        return _read_tsv(raw, path, fields)

    selected, reference = (
        set(_index(table(name, ("FID", "IID")), _sample_id, name)) for name in SAMPLE_FILES
    )
    if (
        not reference <= selected or len(reference) != manifest["reference_count"]
        or len(selected) != manifest["scoring_count"]
    ):
        raise ValueError("Frozen sample lists disagree with the Step 11 manifest")

    frequencies = _index(table(FREQUENCY_FILE, FREQUENCY_FIELDS), lambda row: row["ID"], FREQUENCY_FILE)
    combined = defaultdict(dict)
    for row in table("eligible_variants.tsv", VARIANT_FIELDS):
        group = combined[_model_key(row)]
        if row["SNP"] in group:
            raise ValueError(f"Duplicate SNP in Step 11 model {_model_key(row)}: {row['SNP']}")
        group[row["SNP"]] = row

    models = {}
    pool = {}
    summaries = _index(table("model_summary.tsv", MODEL_FIELDS), _model_key, "model_summary.tsv")
    for key, summary in summaries.items():
        eligible = combined.pop(key, {})
        count = len(eligible)
        expected = "empty" if count == 0 else "single_snp_limited_comparison" if count == 1 else "eligible"
        if summary["retained"] != str(count) or summary["status"] != expected:
            raise ValueError(f"Step 11 retained counts or status disagree for model {key}")
        name = summary["model_file"]
        model_path = Path(name)
        if count:
            if (
                model_path.parent != Path("models") or model_path.suffix != ".tsv"
                or not model_path.stem.isascii() or not model_path.stem.isdecimal()
            ):
                raise ValueError(f"Invalid Step 11 model path: {name!r}")
            model = _index(table(name, VARIANT_FIELDS), lambda row: row["SNP"], name)
            if model != eligible:
                raise ValueError(f"{name}: variants differ from the combined Step 11 table")
            for snp, row in model.items():
                if row["phenotype"] != summary["phenotype"]:
                    raise ValueError(f"{name}: phenotype mismatch for {snp}")
                locus = _validate_variant(row, frequencies.get(snp), manifest["settings"]["reference_build"],
                                          len(reference))
                if snp in pool and pool[snp] != locus:
                    raise ValueError(f"Inconsistent reference identity for {snp}")
                pool[snp] = locus
        elif name:
            raise ValueError(f"Empty model {key} unexpectedly names a variant table")
        models[key] = summary, eligible

    if (
        combined or frequencies.keys() != pool.keys()
        or sum(len(rows) for _, rows in models.values()) != manifest["retained_model_variant_count"]
        or bool(pool) != (manifest["status"] == "eligibility_complete")
        or (pool and len(reference) < 2)
    ):
        raise ValueError("Step 11 models, frequencies or status disagree with the eligibility manifest")
    return manifest, _sha(raw_manifest), snapshots, selected, models, pool, frequencies


def _validate_variant(row, freq, reference_build, reference_count):
    snp = row["SNP"]
    locus = Locus(row["chromosome"], int(row["position"]), row["ref"], row["alt"])
    alleles = {locus.ref, locus.alt}
    if (
        not snp or snp.startswith("#") or any(char.isspace() for char in snp)
        or locus.chromosome not in AUTOSOMES or locus.position < 1
        or len(alleles) != 2 or not alleles <= BASES or row["counted_allele"] not in alleles
        or row["build"] != reference_build or row["variant_key"] != locus.key(reference_build)
    ):
        raise ValueError(f"Invalid frozen locus or counted allele for {snp}")
    weight = float(row["weighted_weight"])
    if not math.isfinite(weight) or weight == 0 or row["equal_weight"] != ("1" if weight > 0 else "-1"):
        raise ValueError(f"Invalid paired weights for {snp}")
    if freq is None or (freq["#CHROM"], freq["REF"], freq["ALT"]) != (
        locus.chromosome, locus.ref, locus.alt,
    ):
        raise ValueError(f"Missing frequency or frequency allele mismatch for {snp}")
    alt_freq = float(freq["ALT_FREQS"])
    effect_freq = float(row["effect_allele_frequency_in_R"])
    observations = int(freq["OBS_CT"])
    expected_freq = alt_freq if row["counted_allele"] == locus.alt else 1 - alt_freq
    if (
        not 0 <= alt_freq <= 1 or not 0 <= effect_freq <= 1
        or not math.isclose(effect_freq, expected_freq, rel_tol=0, abs_tol=1e-15)
        or observations % 2 or not 0 < observations <= 2 * reference_count
        or observations != int(row["observed_alleles_in_R"])
    ):
        raise ValueError(f"Invalid reference frequency or observation count for {snp}")
    return locus


def _pvar_hash(path, pool, build):
    locations = {(locus.chromosome, locus.position) for locus in pool.values()}
    records, identities, digest, _ = _scan_pvar(path, set(pool), locations, build)
    for snp, locus in pool.items():
        if records.get(snp) != [locus] or identities[
            locus.chromosome, locus.position, frozenset((locus.ref, locus.alt))
        ] != 1:
            raise ValueError(f"{path}: frozen variant or allele mismatch for {snp}")
    return digest


def _reference_snapshots(reference, pool, build):
    paths = {}
    for ext in ("pgen", "pvar", "psam"):
        entry = reference[ext]
        path, identity = _snapshot(Path(entry["path"]))
        if identity[2] != entry["size"]:
            raise ValueError(f"{path}: reference size differs from the Step 11 manifest")
        if ext == "pvar":
            digest = _pvar_hash(path, pool, build)
        else:
            with path.open("rb") as handle:
                digest = sha256_file(handle)
        if digest != entry["sha256"] or _snapshot(path) != (path, identity):
            raise ValueError(f"{path}: reference fingerprint differs from the Step 11 manifest")
        paths[ext] = (path, identity)
    return paths


def _check_plink():
    executable = shutil.which(config.PLINK2_EXECUTABLE)
    if executable is None:
        raise RuntimeError(f"PLINK 2 executable not found: {config.PLINK2_EXECUTABLE}")
    executable = str(Path(executable).resolve())
    version = _run_plink([executable, "--version"]).stdout.strip()
    topics = ("score", "score-col-nums", "read-freq", "error-on-freq-calc", "missing", "make-pgen")
    help_text = _run_plink([executable, "--help", *topics]).stdout
    required = [*(f"--{name}" for name in topics), "header-read", "list-variants", "scoresums", "nmissdosage"]
    missing = [flag for flag in required if flag not in help_text]
    if not version.startswith("PLINK v2") or missing:
        raise RuntimeError(f"Unsupported PLINK for Step 12: {version}; missing options: {missing}")
    return executable, version


def _write_ids(path, ids):
    path.write_text("".join(f"{snp}\n" for snp in sorted(ids)), encoding="utf-8")


def _prepare_genotypes(stage, plink, references, pool, selected, build, commands, *, chromosome=None):
    _tsv(stage / "scoring_samples.keep", ("#FID", "IID"),
         ({"#FID": fid, "IID": iid} for fid, iid in sorted(selected)))
    _write_ids(stage / "eligible_variants.extract", pool)
    # Subset the large reference once. The per-model PLINK runs read this small PGEN.
    command = [plink]
    for ext, (path, _) in references.items():
        command.extend([f"--{ext}", str(path)])
    if chromosome is not None:
        command.extend(["--chr", chromosome])
    command.extend([
        "--keep", "scoring_samples.keep", "--extract", "eligible_variants.extract",
        "--make-pgen", "--no-psam-pheno", "--out", "subset",
    ])
    commands.append(command)
    _run_plink(command, cwd=stage)
    _pvar_hash(stage / "subset.pvar", pool, build)


def _read_plink_samples(path, columns, selected):
    rows = _read_tsv(path.read_bytes().removeprefix(b"#"), path, ("IID", *columns))
    indexed = _index(rows, _sample_id, path)
    if indexed.keys() != selected:
        raise ValueError(f"{path}: PLINK sample IDs differ from Step 11")
    return indexed


def _biological_evidence(paths, expected_step7_hash, pool, increment=BIOLOGICAL_INCREMENT):
    if not math.isfinite(increment) or increment < 0:
        raise ValueError(f"Biological increment must be finite and non-negative: {increment}")
    step7, expression = (path.resolve(strict=True) for path in paths)
    ranked, measured = step7.read_bytes(), expression.read_bytes()
    if _sha(ranked) != expected_step7_hash:
        raise ValueError("Biological evidence must use the Step 7 table sealed by Step 11")
    layers = ("EQTL", "PQTL", "SKIN_EXPRESSION")
    rows = _index(_read_tsv(ranked, step7, (
        "SNP", "GENE(S)", "EQTL_SOURCE_STATUS", "PQTL_SOURCE_STATUS", *(f"{layer}_SCORE" for layer in layers),
    )), lambda row: row["SNP"], step7)
    expression_scores = defaultdict(float)
    for measured_gene in _read_tsv(measured, expression, ("GENE", "SKIN_EXPRESSION_SCORE")):
        gene = measured_gene["GENE"]
        score = float(measured_gene["SKIN_EXPRESSION_SCORE"])
        if not math.isfinite(score) or not 0 <= score <= 3:
            raise ValueError(f"Invalid skin-expression score for {gene}")
        expression_scores[gene] = max(expression_scores[gene], score)
    if pool.keys() - rows.keys():
        raise ValueError("Biological evidence is missing retained SNPs")
    evidence = {}
    for snp in pool:
        row = rows[snp]
        measured_scores = [expression_scores[gene] for gene in split_genes(row["GENE(S)"])
                           if gene in expression_scores]
        if row["SKIN_EXPRESSION_SCORE"] and float(row["SKIN_EXPRESSION_SCORE"]) != max(
            measured_scores, default=0,
        ):
            raise ValueError(f"Skin-expression input disagrees with the frozen Step 7 score for {snp}")
        available = (
            row["EQTL_SOURCE_STATUS"] == "all configured files scanned",
            row["PQTL_SOURCE_STATUS"].startswith("scanned available files:"),
            bool(measured_scores),
        )
        statuses = {}
        for layer, present in zip(layers, available):
            value = float(row[f"{layer}_SCORE"]) if row[f"{layer}_SCORE"].strip() else None
            if value is not None and (not math.isfinite(value) or not 0 <= value <= 3):
                raise ValueError(f"Invalid {layer} evidence score for {snp}")
            statuses[f"{layer}_SUPPORT"] = (
                "supported" if value and value > 0
                else "no_support" if present and value == 0 else "unavailable"
            )
        evidence[snp] = {
            **statuses, "BIOLOGICAL_MULTIPLIER":
                1 + increment * sum(value == "supported" for value in statuses.values()),
        }
    provenance = {
        "increment": increment,
        "source_sha256": {str(step7): _sha(ranked), str(expression): _sha(measured)},
    }
    return evidence, provenance


def _score_model(stage, plink, summary, variants, selected, frequencies, commands, evidence=None):
    model_id = Path(summary["model_file"]).stem
    directory = stage / "models" / model_id
    directory.mkdir(parents=True)
    _write_ids(directory / "variants.extract", variants)
    weight_columns = ("WEIGHTED_WEIGHT", "EQUAL_WEIGHT")
    extra = BIOLOGICAL_WEIGHT_FIELDS if evidence is not None else ()
    _tsv(directory / "weights.tsv", ("ID", "COUNTED_ALLELE", *weight_columns, *extra), (
        {"ID": snp, "COUNTED_ALLELE": row["counted_allele"], "WEIGHTED_WEIGHT": row["weighted_weight"],
         "EQUAL_WEIGHT": row["equal_weight"], **({**evidence[snp], "BIOLOGICAL_WEIGHT":
             float(row["weighted_weight"]) * evidence[snp]["BIOLOGICAL_MULTIPLIER"]} if extra else {})}
        for snp, row in sorted(variants.items())
    ))
    _tsv(directory / FREQUENCY_FILE, FREQUENCY_FIELDS, (frequencies[snp] for snp in sorted(variants)))
    prefix = f"models/{model_id}"
    command = [
        plink, "--pfile", "subset", "--extract", f"{prefix}/variants.extract",
        "--read-freq", f"{prefix}/{FREQUENCY_FILE}", "--error-on-freq-calc",
        "--score", f"{prefix}/weights.tsv", "1", "2", "header-read", "list-variants", "cols=fid,scoresums",
        "--score-col-nums", "3,4,5" if extra else "3,4",
        "--missing", "sample-only", "scols=fid,nmissdosage,nobs",
        "--out", f"{prefix}/plink",
    ]
    commands.append(command)
    result = _run_plink(command, cwd=stage)

    used = (directory / "plink.sscore.vars").read_text(encoding="utf-8").splitlines()
    if len(used) != len(variants) or set(used) != variants.keys():
        raise ValueError(f"Model {model_id}: PLINK used a different set of SNPs than Step 11")
    if "skipped" in result.stderr.lower():
        raise ValueError(f"Model {model_id}: PLINK skipped a scoring or frequency record\n{result.stderr}")

    methods = ("weighted", "equal", "biological") if extra else ("weighted", "equal")
    sums = _read_plink_samples(
        directory / "plink.sscore", tuple(f"{m.upper()}_WEIGHT_SUM" for m in methods), selected,
    )
    missing = _read_plink_samples(directory / "plink.smiss", ("MISSING_DOSAGE_CT", "OBS_CT"), selected)
    size = len(variants)
    rows = []
    for fid, iid in sorted(selected):
        scores, counts = sums[fid, iid], missing[fid, iid]
        raw = {f"{m}_raw": scores[f"{m.upper()}_WEIGHT_SUM"] for m in methods}
        if not all(math.isfinite(float(value)) for value in raw.values()):
            raise ValueError(f"Model {model_id}: nonfinite raw score for {(fid, iid)}")
        imputed = int(counts["MISSING_DOSAGE_CT"])
        if int(counts["OBS_CT"]) != size or not 0 <= imputed <= size:
            raise ValueError(f"Model {model_id}: invalid PLINK dosage coverage for {(fid, iid)}")
        coverage = "complete" if imputed == 0 else "fully_imputed" if imputed == size else "partially_imputed"
        rows.append({
            **summary, "model_id": model_id, "FID": fid, "IID": iid,
            **raw,
            "eligible_loci": size, "observed_loci": size - imputed, "imputed_loci": imputed,
            "coverage_status": coverage,
        })
    return rows


def _write_manifest(stage, metadata):
    metadata["outputs_sha256"] = {
        str(path.relative_to(stage)): _sha(path.read_bytes())
        for path in sorted(stage.rglob("*")) if path.is_file()
    }
    (stage / "manifest.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8",
    )


def _publish(stage, output):
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new Step 12 output directory: {output}")
    stage.rename(output)


def run_paired_scores(
    eligibility: Path, output: Path, biological_evidence: tuple[Path, Path] | None = None,
    biological_increment: float = BIOLOGICAL_INCREMENT,
) -> dict:
    """Verify and consume a Phase C checkpoint and publish the Phase D raw sums."""
    eligibility = eligibility.resolve(strict=True)
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new Step 12 output directory: {output}")
    output = output.resolve()
    if eligibility in output.parents:
        raise ValueError("Step 12 outputs must be outside the Step 11 checkpoint")

    upstream, upstream_hash, snapshots, selected, models, pool, frequencies = _read_checkpoint(eligibility)
    metadata = {
        "status": "raw_scores_complete" if pool else "no_eligible_models",
        "step11_status": upstream["status"],
        "step11_manifest_path": str(eligibility / "upstream_manifest.json"),
        "step11_manifest_sha256": upstream_hash,
        "step11_inputs_sha256": {name: _sha(raw) for name, raw in sorted(snapshots.items())},
        "reference": upstream["reference"],
        "scoring_count": len(selected),
        "reference_count": upstream["reference_count"],
        "model_count": sum(bool(variants) for _, variants in models.values()),
        "skipped_empty_model_count": sum(not variants for _, variants in models.values()),
        "imputation": "mean dosage from Step 11 frozen reference frequencies",
        "coverage_source": "PLINK --missing sample-only, MISSING_DOSAGE_CT and OBS_CT",
        "plink_version": None,
        "plink_commands": [],
    }
    build = upstream["settings"]["reference_build"]
    evidence = None
    fields = SCORE_FIELDS
    if biological_evidence is not None:
        evidence, metadata["biological"] = _biological_evidence(
            biological_evidence, upstream["step7_sha256"], pool, biological_increment,
        )
        fields = (*fields, "biological_raw")
    references = _reference_snapshots(upstream["reference"], pool, build) if pool else {}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".phase-d-", dir=output.parent) as scratch:
        stage = Path(scratch) / "checkpoint"
        stage.mkdir()
        for filename in (*SAMPLE_FILES, FREQUENCY_FILE):
            (stage / filename).write_bytes(snapshots[filename])
        rows, summary_rows = [], []
        try:
            if pool:
                plink, metadata["plink_version"] = _check_plink()
                _prepare_genotypes(
                    stage, plink, references, pool, selected, build, metadata["plink_commands"],
                )
            for summary, variants in models.values():
                if variants:
                    rows.extend(_score_model(
                        stage, plink, summary, variants, selected, frequencies,
                        metadata["plink_commands"], evidence,
                    ))
                summary_rows.append({
                    **summary, "model_id": Path(summary["model_file"]).stem if variants else "",
                    "scoring_status": "scored" if variants else "skipped_empty",
                })
            if any(_snapshot(path) != (path, identity) for path, identity in references.values()):
                raise RuntimeError("Reference files changed during Step 12")
        except (OSError, ValueError, RuntimeError) as exc:
            failed = Path(scratch) / "diagnostics"
            failed.mkdir()
            for log in stage.rglob("*.log"):
                target = failed / log.relative_to(stage)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(log, target)
            _write_manifest(failed, {**metadata, "status": "scoring_failed", "error": str(exc)})
            _publish(failed, output)
            raise

        _tsv(stage / "model_summary.tsv", (*MODEL_FIELDS, "model_id", "scoring_status"), summary_rows)
        if pool:
            _tsv(stage / "individual_scores.tsv", fields, rows)
            for ext in references:
                (stage / f"subset.{ext}").unlink()
        metadata["individual_score_rows"] = len(rows)
        _write_manifest(stage, metadata)
        _publish(stage, output)
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eligibility-input", type=Path, required=True)
    parser.add_argument("--scores-output", type=Path, required=True)
    parser.add_argument("--biological-evidence", type=Path, nargs=2, metavar=("STEP7", "SKIN_EXPRESSION"))
    args = parser.parse_args()
    metadata = run_paired_scores(args.eligibility_input, args.scores_output, args.biological_evidence)
    if metadata["status"] == "no_eligible_models":
        parser.exit(
            1, f"Step 12: no eligible models ({metadata['step11_status']}). See {args.scores_output}.\n",
        )
    print(f"Step 12 status: {metadata['status']}")


if __name__ == "__main__":
    main()
