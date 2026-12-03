"""Compare frozen GCAT pigmentation scores with published polygenic scores."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import tempfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from pipeline.ld_clumping import _run_plink
from pipeline.paired_scores import (
    FREQUENCY_FIELDS,
    SAMPLE_FILES,
    _check_plink,
    _index,
    _prepare_genotypes,
    _publish,
    _read_checkpoint,
    _read_plink_samples,
    _sample_id,
    _write_manifest,
)
from pipeline.score_eligibility import (
    AUTOSOMES,
    BASES,
    COMPLEMENT,
    _chrom,
    _harmonise,
    _read_tsv,
    _scan_pvar,
    _sha,
    _snapshot,
    _tsv,
)
from pipeline.score_standardization import _sealed_file
from pipeline.utils import sha256_file

REPO_ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Benchmark:
    phenotype: str
    initial_sample_size: str
    study_direction: str
    published_direction: str
    direction_label: str


BENCHMARKS = {
    "PGS001897": Benchmark(
        "Skin color", "4,985 Iberian ancestry individuals", "lighter skin", "darker skin", "darker",
    ),
    "PGS001937": Benchmark(
        "Ease of skin tanning", "4,973 Iberian ancestry individuals", "tans more readily",
        "tans less readily", "less_tanning",
    ),
}

SOURCE_FIELDS = ("rsID", "hm_rsID", "hm_chr", "hm_pos", "effect_allele", "other_allele", "effect_weight")
AUDIT_FIELDS = ("source_row", *SOURCE_FIELDS, "reference_id", "variant_key", "counted_allele",
                "allele_alignment", "reason")
METHODS = ("weighted", "equal")
AGREEMENT_FIELDS = ("method", "spearman_rho", "sample_count", "status")
SUMMARY_FIELDS = ("trait", "published_pgs", *AGREEMENT_FIELDS, "benchmark_path")


def _read_published(data, score_id):
    with io.TextIOWrapper(io.BytesIO(gzip.decompress(data)), encoding="utf-8", newline="") as handle:
        meta = {}
        for line in handle:
            if not line.startswith("#"):
                break
            if "=" in line and not line.startswith("##"):
                key, value = line[1:].rstrip().split("=", 1)
                meta[key] = value
        else:
            raise ValueError(f"{score_id} file has no variant table")
        columns = line.rstrip().split("\t")
        if (not set(SOURCE_FIELDS) <= set(columns) or len(set(columns)) != len(columns)
                or any(col.startswith(("dosage_", "is_dominant", "is_recessive")) for col in columns)):
            raise ValueError(f"Expected additive {score_id} scoring columns")
        rows = []
        for i, values in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(values) != len(columns):
                raise ValueError(f"Malformed {score_id} variant row {i}")
            rows.append(dict(zip(columns, values)) | {"source_row": i})
    if (meta.get("pgs_id"), meta.get("HmPOS_build"), meta.get("weight_type")) != (
        score_id, "GRCh38", "beta"
    ) or meta.get("variants_number") != str(len(rows)):
        raise ValueError(f"Expected a GRCh38 {score_id} file with the declared number of beta weights")
    return rows


def _match_variants(source_rows, pvar):
    audit, targets, ids = [], {}, set()
    for source in source_rows:
        row = {key: source[key] for key in ("source_row", *SOURCE_FIELDS)}
        audit.append(row)
        chrom, pos = _chrom(row["hm_chr"]), row["hm_pos"]
        ea, oa = row["effect_allele"].upper(), row["other_allele"].upper()
        if not chrom or not pos.isascii() or not pos.isdecimal() or int(pos) <= 0:
            row["reason"] = "missing_harmonised_position"
        elif chrom not in AUTOSOMES:
            row["reason"] = "non_autosomal"
        elif ea == oa or not ea or not oa or not set(ea + oa) <= BASES:
            row["reason"] = "unsupported_source_alleles"
        elif len(ea) == len(oa) == 1 and ea.translate(COMPLEMENT) == oa:
            row["reason"] = "unresolved_palindromic_strand"
        else:
            try:
                valid_weight = math.isfinite(float(row["effect_weight"]))
            except ValueError:
                valid_weight = False
            if not valid_weight:
                row["reason"] = "invalid_weight"
                continue
            aliases = {row[key] for key in ("hm_rsID", "rsID") if row[key].startswith("rs")}
            if not aliases:
                row["reason"] = "missing_variant_id"
                continue
            ids.update(aliases)
            targets[row["source_row"]] = (chrom, int(pos), ea, oa, sorted(aliases))

    records, identities, digest, _ = _scan_pvar(
        pvar, ids, {target[:2] for target in targets.values()}, "GRCh38",
    )
    matches = {}
    for row in audit:
        target = targets.get(row["source_row"])
        if target is None:
            continue
        *alleles, aliases = target
        chrom, pos, ea, oa = alleles
        successful = []
        reasons = []
        for snp in aliases:
            loci = records.get(snp, [])
            if len(ea) == len(oa) == 1:
                locus, counted, alignment, reason = _harmonise(alleles, loci, identities, None)
            elif (len(loci) == 1 and (loci[0].chromosome, loci[0].position) == (chrom, pos)
                  and {loci[0].ref, loci[0].alt} == {ea, oa}
                  and identities[chrom, pos, frozenset((ea, oa))] == 1):
                locus, counted, alignment, reason = loci[0], ea, "exact_sequence", ""
            else:
                locus, counted, alignment, reason = None, "", "", "unresolved_sequence_variant"
            if locus:
                successful.append((snp, locus, counted, alignment))
            elif loci:
                reasons.append(reason)
        if len(successful) == 1:
            snp, locus, counted, alignment = successful[0]
            row.update(reference_id=snp, variant_key=locus.key("GRCh38"), counted_allele=counted,
                       allele_alignment=alignment, reason="matched")
            matches[row["source_row"]] = locus
        else:
            row["reason"] = ("ambiguous_reference_match" if successful else
                             "|".join(sorted(set(reasons))) or "missing_reference_variant")
    frequencies = Counter(row["reference_id"] for row in audit if row["reason"] == "matched")
    pool = {}
    for row in audit:
        if row["reason"] == "matched":
            snp = row["reference_id"]
            if frequencies[snp] > 1:
                row["reason"] = "duplicate_published_target"
            else:
                pool[snp] = matches[row["source_row"]]
    return audit, pool, digest


def _study_scores(standardized, manifest, upstream, selected, benchmark):
    name = "individual_scores.tsv"
    rows = _read_tsv(_sealed_file(standardized, manifest, name), standardized / name, (
        "analysis_id", "phenotype", "primary_domain", "weighted_z", "equal_z", "FID", "IID",
    ))
    models = {}
    for analysis_id, analysis in upstream["analyses"].items():
        settings = analysis["settings"]
        match = settings.get("catalog_match", {})
        if (match.get("PUBMEDID"), match.get("DISEASE/TRAIT"), match.get("INITIAL SAMPLE SIZE")) == (
            "36672889", benchmark.phenotype, benchmark.initial_sample_size
        ):
            models[analysis_id] = settings
    if len(models) != 1:
        raise ValueError(
            f"Benchmark requires one reviewed GCAT {benchmark.phenotype} analysis (PMID 36672889)"
        )
    analysis_id, settings = next(iter(models.items()))
    if settings["higher_phenotype_means"].strip().lower() != benchmark.study_direction:
        raise ValueError(f"GCAT Table S1 direction differs from the checkpoint for {benchmark.phenotype}")
    study = _index((row for row in rows if row["analysis_id"] == analysis_id
                    and row["primary_domain"] == "pigmentation" and row["phenotype"] == benchmark.phenotype),
                   _sample_id, "Step 13 GCAT pigmentation scores")
    if study.keys() != selected or not selected:
        raise ValueError("Step 13 GCAT pigmentation scores do not cover the frozen samples")
    if any(not math.isfinite(float(row[f"{method}_z"])) for row in study.values() for method in METHODS):
        raise ValueError("GCAT skin-colour scores must be finite")
    return study


def _calculate(stage, plink, files, pool, audit, selected, reference, commands, score_id):
    _prepare_genotypes(stage, plink, files, pool, selected, "GRCh38", commands)
    keep = "reference_samples.keep"
    _tsv(stage / keep, ("#FID", "IID"), ({"#FID": f, "IID": i} for f, i in sorted(reference)))
    command = [plink, "--pfile", "subset", "--keep", keep, "--nonfounders", "--freq",
               "cols=chrom,ref,alt,altfreq,nobs", "--out", "reference"]
    commands.append(command)
    _run_plink(command, cwd=stage)
    freq_file = stage / "reference.afreq"
    freq = _index(_read_tsv(freq_file.read_bytes(), freq_file, FREQUENCY_FIELDS),
                  lambda row: row["ID"], f"{score_id} frequencies")
    if freq.keys() != pool.keys():
        raise ValueError("PLINK frequency report differs from the matched benchmark variants")
    for snp, locus in pool.items():
        row = freq[snp]
        if (row["#CHROM"], row["REF"], row["ALT"]) != (locus.chromosome, locus.ref, locus.alt):
            raise ValueError(f"PLINK frequency alleles differ for {snp}")
        observed = int(row["OBS_CT"])
        if not 0 <= observed <= 2 * len(reference):
            raise ValueError(f"Invalid PLINK frequency count for {snp}")
        if observed and not 0 <= float(row["ALT_FREQS"]) <= 1:
            raise ValueError(f"Invalid PLINK frequency for {snp}")
    variants = []
    for row in audit:
        if row["reason"] != "matched":
            continue
        snp = row["reference_id"]
        if int(freq[snp]["OBS_CT"]) == 0:
            row["reason"] = "no_reference_dosage_for_imputation"
            continue
        row["reason"] = "used"
        variants.append({"ID": snp, "ALLELE": row["counted_allele"], score_id: row["effect_weight"]})
    if not variants:
        raise ValueError("No benchmark variants with observed dosages in the frozen reference samples")
    _tsv(stage / "weights.tsv", ("ID", "ALLELE", score_id), variants)
    _tsv(stage / "frequencies.afreq", FREQUENCY_FIELDS, (freq[row["ID"]] for row in variants))
    command = [
        plink, "--pfile", "subset", "--read-freq", "frequencies.afreq", "--error-on-freq-calc",
        "--score", "weights.tsv", "1", "2", "3", "header-read", "list-variants",
        "cols=fid,denom,scoresums", "--out", "benchmark",
    ]
    commands.append(command)
    result = _run_plink(command, cwd=stage)
    used = (stage / "benchmark.sscore.vars").read_text().splitlines()
    if "skipped" in result.stderr.lower() or len(used) != len(variants) or set(used) != {
        row["ID"] for row in variants
    }:
        raise ValueError("PLINK used a different variant set than the benchmark weights")
    sum_column = f"{score_id}_SUM"
    scores = _read_plink_samples(stage / "benchmark.sscore", (sum_column, "DENOM"), selected)
    if any(int(row["DENOM"]) != 2 * len(used) or not math.isfinite(float(row[sum_column]))
           for row in scores.values()):
        raise ValueError(f"Invalid {score_id} sums or allele counts")
    return {sample: float(row[sum_column]) for sample, row in scores.items()}, len(used)


def run_benchmark(
    standardized: Path, output: Path, score_id: str, score_file: Path | None = None,
    *, legacy_agreement: bool = False,
) -> dict:
    """Calculate published-weight sums and report tie-aware agreement on the frozen IDs."""
    benchmark = BENCHMARKS[score_id]
    score_file = score_file or REPO_ROOT / "published_PGS" / f"{score_id}_hmPOS_GRCh38.txt.gz"
    standardized = standardized.resolve(strict=True)
    step13_raw = (standardized / "manifest.json").read_bytes()
    step13 = json.loads(step13_raw)
    eligibility = Path(step13["step11_checkpoint"]).resolve(strict=True)
    raw_scores = Path(step13["step12_checkpoint"]).resolve()
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new {score_id} benchmark directory: {output}")
    output = output.resolve()
    if any(output.is_relative_to(folder) or folder.is_relative_to(output)
           for folder in (standardized, raw_scores, eligibility)):
        raise ValueError("Benchmark output must be separate from the Steps 11–13 checkpoints")
    upstream, digest, snapshots, selected, _, _, _ = _read_checkpoint(eligibility)
    if step13["step11_manifest_sha256"] != digest or upstream["settings"]["reference_build"] != "GRCh38":
        raise ValueError("Benchmark requires the GRCh38 reference sealed by Step 11 and used by Step 13")
    study = _study_scores(standardized, step13, upstream, selected, benchmark)
    reference = {_sample_id(row) for row in _read_tsv(
        snapshots[SAMPLE_FILES[1]], eligibility / SAMPLE_FILES[1], ("FID", "IID"),
    )}
    files = {ext: _snapshot(Path(entry["path"])) for ext, entry in upstream["reference"].items()}
    score_file = score_file.resolve(strict=True)
    source = score_file.read_bytes()
    audit, pool, pvar_digest = _match_variants(_read_published(source, score_id), files["pvar"][0])
    for ext, (path, _) in files.items():
        with path.open("rb") as handle:
            observed = pvar_digest if ext == "pvar" else sha256_file(handle)
        if observed != upstream["reference"][ext]["sha256"]:
            raise ValueError(f"{path}: reference fingerprint differs from the Step 11 manifest")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pgs-benchmark-", dir=output.parent) as scratch:
        work = Path(scratch)
        stage = work / "result"
        stage.mkdir()
        commands = []
        plink, version = _check_plink()
        if not pool:
            raise ValueError(f"No {score_id} variants matched the frozen reference")
        scores, count = _calculate(work, plink, files, pool, audit, selected, reference, commands, score_id)
        if any(_snapshot(path) != (path, identity) for path, identity in files.values()):
            raise RuntimeError(f"Reference files changed during {score_id} scoring")
        published_column = f"{score_id.lower()}_raw"
        study_columns = {method: f"{method}_{benchmark.direction_label}_z" for method in METHODS}
        orientation = 1 if benchmark.study_direction == benchmark.published_direction else -1
        rows = [
            {"FID": fid, "IID": iid, published_column: scores[fid, iid],
             **{column: orientation * float(study[fid, iid][f"{method}_z"])
                for method, column in study_columns.items()}}
            for fid, iid in sorted(selected)
        ]
        ranks = pd.DataFrame(rows)[[published_column, *study_columns.values()]].rank()
        correlations = []
        for method in METHODS:
            a, b = ranks[study_columns[method]], ranks[published_column]
            rho = float(a.corr(b)) if a.nunique() > 1 and b.nunique() > 1 else None
            correlations.append({"method": method, "spearman_rho": rho, "sample_count": len(rows),
                                 "status": "defined" if rho is not None else "constant_score"})
        if legacy_agreement:
            _tsv(stage / "agreement.tsv", AGREEMENT_FIELDS, correlations)
        _tsv(stage / "individual_scores.tsv", tuple(rows[0]), rows)
        _tsv(stage / "variant_audit.tsv", AUDIT_FIELDS, audit)
        metadata = {
            "status": "benchmark_complete", "interpretation": "Agreement with the published score",
            "trait": benchmark.phenotype,
            "published_higher_score_means": benchmark.published_direction,
            "study_higher_score_means": benchmark.study_direction,
            "study_orientation_multiplier": orientation,
            "method": "Spearman correlation with average ranks for ties",
            "score_id": score_id, "score_path": str(score_file),
            "score_sha256": _sha(source),
            "step13_manifest_sha256": _sha(step13_raw), "step11_manifest_sha256": digest,
            "published_variant_count": len(audit), "used_variant_count": count,
            "exclusion_counts": dict(Counter(row["reason"] for row in audit if row["reason"] != "used")),
            "sample_count": len(selected), "reference_count": len(reference),
            "imputation": "Mean dosage from the frozen Step 11 reference samples, including nonfounders",
            "plink_version": version, "plink_commands": commands,
        }
        if not legacy_agreement:
            metadata["agreement"] = correlations
        _write_manifest(stage, metadata)
        _publish(stage, output)
    return metadata


def run_pgs001897_benchmark(standardized: Path, output: Path, score_file: Path | None = None) -> dict:
    """Retain the original skin-colour entry point and agreement table."""
    return run_benchmark(standardized, output, "PGS001897", score_file, legacy_agreement=True)


def write_benchmark_summary(scores_root: Path) -> Path:
    """Rebuild the cross-trait summary from the completed benchmark checkpoints."""
    root = scores_root.resolve(strict=True)
    manifests = set(root.glob("*/benchmarks/*/manifest.json"))
    legacy = root / "skin_colour_pgs001897/pgs001897/manifest.json"
    if legacy.is_file():
        manifests.add(legacy)
    if not manifests:
        raise ValueError(f"No benchmark manifests found under {root}")
    rows = []
    for path in sorted(manifests):
        metadata = json.loads(path.read_bytes())
        if metadata.get("status") != "benchmark_complete":
            continue
        score_id = metadata["score_id"]
        agreements = metadata.get("agreement")
        if agreements is None:
            name = "agreement.tsv"
            agreements = _read_tsv(
                _sealed_file(path.parent, metadata, name), path.parent / name, AGREEMENT_FIELDS,
            )
        if sorted(row["method"] for row in agreements) != sorted(METHODS):
            raise ValueError(f"Expected one agreement row per scoring method in {path.parent}")
        for row in agreements:
            if int(row["sample_count"]) != metadata["sample_count"]:
                raise ValueError(f"Agreement sample count differs from the manifest in {path.parent}")
            rows.append({
                **row, "trait": metadata.get("trait") or BENCHMARKS[score_id].phenotype,
                "published_pgs": score_id, "benchmark_path": path.parent.relative_to(root).as_posix(),
            })
    if not rows:
        raise ValueError(f"No completed benchmarks found under {root}")
    indexed = _index(
        rows, lambda row: (row["trait"], row["published_pgs"], row["method"]), "Benchmark summary",
    )
    output = root / "benchmark_summary.tsv"
    with tempfile.TemporaryDirectory(prefix=".benchmark-summary-", dir=root) as scratch:
        staged = Path(scratch) / output.name
        _tsv(staged, SUMMARY_FIELDS, (indexed[key] for key in sorted(indexed)))
        staged.replace(output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--standardized-input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--score-id", choices=BENCHMARKS)
    parser.add_argument("--score-file", type=Path)
    parser.add_argument("--summary-root", type=Path,
                        help="Rebuild benchmark_summary.tsv under this score root")
    args = parser.parse_args()
    if args.summary_root is not None:
        if any((args.standardized_input, args.output, args.score_id, args.score_file)):
            parser.error("--summary-root is a separate operation")
        print(write_benchmark_summary(args.summary_root))
        return
    if args.standardized_input is None or args.output is None:
        parser.error("Benchmark scoring requires --standardized-input and --output")
    score_id = args.score_id or "PGS001897"
    result = run_benchmark(
        args.standardized_input, args.output, score_id, args.score_file,
        legacy_agreement=args.score_id is None,
    )
    print(f"{score_id} used {result['used_variant_count']} of {result['published_variant_count']} variants")


if __name__ == "__main__":
    main()
