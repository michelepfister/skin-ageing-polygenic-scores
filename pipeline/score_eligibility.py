"""Step 11: prepare shared sample and variant inputs for paired genetic scores."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import statistics
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from itertools import combinations
from pathlib import Path

from pipeline import config
from pipeline.ld_clumping import _run_plink, validate_ld_parameters
from pipeline.reference_samples import read_samples, requested_samples
from pipeline.utils import file_identity, sha256_file

AUTOSOMES = {str(i) for i in range(1, 23)}
BASES = set("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
ASSEMBLIES = {"grch37": "GRCh37", "hg19": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}
MODEL_FIELDS = (
    "SNP", "primary_domain", "analysis_id", "phenotype", "build", "chromosome", "position",
    "effect_allele", "other_allele", "signed_effect", "units", "effect_source_id", "scientific_key",
    "discovery_pvalue",
)
VARIANT_FIELDS = (
    "analysis_id", "phenotype", "primary_domain", "SNP", "variant_key", "build", "chromosome",
    "position", "ref", "alt", "counted_allele", "weighted_weight", "equal_weight",
    "effect_allele_frequency_in_R", "observed_alleles_in_R", "effect_source_id", "scientific_key",
    "units", "domain_rank", "discovery_pvalue", "harmonisation", "harmonisation_evidence",
)
AUDIT_FIELDS = (
    *VARIANT_FIELDS, "biological_priority_score", "pvalue_status", "verified", "qc_pass",
    "source_build", "source_chromosome", "source_position", "source_effect_allele", "source_other_allele",
    "I_observed", "R_observed", "I_call_rate", "R_call_rate", "reason", "phase_b_reasons",
    "ld_index_snp", "ld_index_rank", "ld_index_pvalue", "ld_index_variant_key", "ld_r2",
    "ld_distance_bp", "ld_joint_observed",
)
SAMPLE_FIELDS = ("FID", "IID", "PAT", "MAT", "SuperPop", "Population", "founder", "observed", "call_rate")


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _read_tsv(raw: bytes, path: Path, required) -> list[dict]:
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    fields = reader.fieldnames or []
    if not set(required) <= set(fields) or len(fields) != len(set(fields)):
        raise ValueError(f"{path}: missing required or duplicate columns ({', '.join(required)})")
    rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path}: malformed TSV row")
    return rows


def _tsv(path, columns, rows):
    stream = (gzip.open(path, "wt", encoding="utf-8", newline="") if path.suffix == ".gz"
              else path.open("w", encoding="utf-8", newline=""))
    with stream as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _assembly(value):
    builds = {ASSEMBLIES[token.strip().lower()] for token in value.split("/")
              if token.strip().lower() in ASSEMBLIES}
    if len(builds) != 1 or any(token.strip().lower() not in ASSEMBLIES for token in value.split("/")):
        raise ValueError(f"Unsupported reference build: {value}")
    return builds.pop()


def _chrom(value):
    return value.strip().upper().removeprefix("CHR")


def _decimal(value):
    try:
        number = Decimal(value)
    except InvalidOperation:
        return None
    return number if number.is_finite() else None


@dataclass(frozen=True)
class Locus:
    chromosome: str
    position: int
    ref: str
    alt: str

    def key(self, build):
        return f"{build}:{self.chromosome}:{self.position}:{self.ref}:{self.alt}"


@dataclass
class Analysis:
    settings: dict
    effects: dict[str, dict]
    audit_reasons: dict[str, set[str]]
    hashes: dict

    @property
    def id(self):
        return self.settings["analysis_id"]


def _load_analysis(folder, candidates, candidate_hash):
    manifest_path = folder / "effect_manifest.json"
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest.get("status") not in {"effects_curated", "no_verified_effects"}:
        raise ValueError(f"{folder}: Step 10 must curate a chosen GWAS analysis first")
    if manifest.get("step7_sha256") != candidate_hash:
        raise ValueError(f"{folder}: Step 10 used a different Step 7 snapshot")
    settings = manifest["analysis"]
    metadata_fields = ("analysis_id", "phenotype", "build", "units", "ancestry", "model",
                       "effect_type", "source_sha256")
    for field in metadata_fields:
        if not isinstance(settings.get(field), str) or not settings[field].strip():
            raise ValueError(f"{folder}: missing Step 10 analysis {field}")
    effects_path = folder / "verified_effects.tsv"
    effect_bytes = effects_path.read_bytes()
    required = MODEL_FIELDS if manifest["verified_effects"] else MODEL_FIELDS[:9]
    rows = _read_tsv(effect_bytes, effects_path, required)
    effect_audit = folder / "effect_associations.tsv"
    audit_bytes = effect_audit.read_bytes()
    reasons = defaultdict(set)
    selected = {}
    for row in _read_tsv(audit_bytes, effect_audit, ("SNP", "analysis_id", "reason")):
        if row["analysis_id"] != settings["analysis_id"] or row["SNP"] not in candidates or not row["reason"]:
            raise ValueError(f"{effect_audit}: association audit does not match the Step 10 analysis")
        reasons[row["SNP"]].add(row["reason"])
        if row["reason"] == "selected":
            if row["SNP"] in selected:
                raise ValueError(f"{effect_audit}: duplicate selected association")
            selected[row["SNP"]] = row
    effects = {}
    for row in rows:
        snp = row["SNP"]
        if (
            snp not in selected or snp in effects
            or row["primary_domain"] != candidates[snp]["PRIMARY_DOMAIN"]
            or any(row.get(field) != settings[field] for field in metadata_fields)
            or any(row[field] != selected[snp].get(field) for field in MODEL_FIELDS)
            or not row["effect_source_id"] or not row["scientific_key"]
        ):
            raise ValueError(f"{effects_path}: inconsistent verified association for {snp}")
        effects[snp] = row
    if (
        len(effects) != manifest["verified_effects"] or effects.keys() != selected.keys()
        or reasons.keys() != candidates.keys() or bool(effects) != (manifest["status"] == "effects_curated")
    ):
        raise ValueError(f"{folder}: Step 10 tables disagree with the manifest or candidates")
    return Analysis(settings, effects, reasons, {
        "effect_manifest": _sha(manifest_bytes), "verified_effects": _sha(effect_bytes),
        "effect_associations": _sha(audit_bytes), "ledger": manifest.get("ledger_sha256"),
    })


def _read_candidates(raw, path):
    rows = _read_tsv(raw, path, ("SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK"))
    candidates = {}
    for row in rows:
        snp = row["SNP"]
        rank = _decimal(row["DOMAIN_RANK"])
        if (
            not snp or re.search(r"\s", snp) or not row["PRIMARY_DOMAIN"].strip() or snp in candidates
            or rank is None or rank < 1 or rank != rank.to_integral_value()
        ):
            raise ValueError(f"{path}: invalid or duplicate Step 7 candidate {snp!r}")
        candidates[snp] = row
    if not candidates:
        raise ValueError(f"{path}: expected at least one Step 7 candidate")
    return candidates


def _read_options(path):
    raw = path.read_bytes() if path is not None else b"{}"
    options = json.loads(raw)
    defaults = {
        "sample_call_rate": 0.95, "variant_call_rate": 0.98,
        "ld_r2": config.LD_R2_THRESHOLD, "ld_window_kb": config.LD_WINDOW_KB,
        "reference_build": config.LD_REFERENCE_BUILD, "reference_prefix": str(config.LD_REFERENCE_PREFIX),
        "scoring_samples": None, "reference_samples": None, "harmonisation": None,
        "domains": list(config.DEFAULT_DOMAIN_NAMES),
    }
    if not isinstance(options, dict) or options.keys() - defaults.keys():
        raise ValueError("Unknown or invalid Step 11 configuration")
    options = defaults | options
    for key in ("sample_call_rate", "variant_call_rate", "ld_r2", "ld_window_kb"):
        if type(options[key]) not in (float, int) or not math.isfinite(options[key]):
            raise ValueError(f"{key} must be a finite number")
    for key in ("sample_call_rate", "variant_call_rate"):
        if not 0 <= options[key] <= 1:
            raise ValueError(f"{key} must be in [0, 1]")
    validate_ld_parameters(options["ld_r2"], options["ld_window_kb"])
    domains = options["domains"]
    if (not isinstance(domains, list) or not domains
            or any(not isinstance(domain, str) or not domain.strip() for domain in domains)
            or len(set(domains)) != len(domains)):
        raise ValueError("domains must be a nonempty list of distinct domain names")
    if not isinstance(options["reference_build"], str):
        raise ValueError("reference_build must be an assembly name")
    options["reference_build"] = _assembly(options["reference_build"])
    base = path.parent if path is not None else Path.cwd()
    for key in ("reference_prefix", "scoring_samples", "reference_samples", "harmonisation"):
        if options[key] is not None or key == "reference_prefix":
            if not isinstance(options[key], str) or not options[key].strip():
                raise ValueError(f"{key} must be a nonempty path")
            options[key] = str((base / options[key]).absolute())
    return options, _sha(raw)


def _read_overrides(spec, analyses, build):
    if spec is None:
        return {}
    path, raw = spec
    columns = ("analysis_id", "SNP", "scientific_key", "target_build", "chromosome", "position",
               "effect_allele", "other_allele", "verification_evidence")
    effects = {(a.id, snp): row for a in analyses for snp, row in a.effects.items()}
    overrides = {}
    for row in _read_tsv(raw, path, columns):
        key = row["analysis_id"], row["SNP"]
        if (
            key not in effects or key in overrides or row["scientific_key"] != effects[key]["scientific_key"]
            or row["target_build"] != build or not row["verification_evidence"].strip()
        ):
            raise ValueError(f"{path}: invalid, duplicate or stale harmonisation evidence for {key}")
        overrides[key] = row
    return overrides


def _target(effect, override, build):
    ea, oa = effect["effect_allele"], effect["other_allele"]
    if len(ea) != 1 or len(oa) != 1 or not {ea, oa} <= BASES or ea == oa:
        return None, "unsupported_source_alleles"
    palindromic = ea.translate(COMPLEMENT) == oa
    if override is None and effect["build"] != build:
        return None, "build_mismatch_requires_documented_remap"
    if override is None and palindromic:
        return None, "unresolved_palindromic_strand"
    mapped = override or effect
    chrom, pos = _chrom(mapped["chromosome"]), int(mapped["position"])
    if chrom not in AUTOSOMES:
        return None, "non_autosomal"
    if pos <= 0:
        return None, "invalid_position"
    new_pair = mapped["effect_allele"], mapped["other_allele"]
    if new_pair not in {(ea, oa), (ea.translate(COMPLEMENT), oa.translate(COMPLEMENT))}:
        raise ValueError(f"Harmonisation evidence changes effect allele identity for {effect['SNP']}")
    if override and effect["build"] == build and (
        chrom != _chrom(effect["chromosome"]) or pos != int(effect["position"])
    ):
        raise ValueError(f"Same-build strand evidence changes coordinates for {effect['SNP']}")
    return (chrom, pos, *new_pair), ""


def _scan_pvar(path, ids, locations, build):
    """Hash one streamed PVAR and keep records at candidate IDs or coordinates."""
    lines_by_id = defaultdict(list)
    identities = Counter()
    coordinate_index = defaultdict(set)
    for chrom, pos in locations:
        coordinate_index[str(pos).encode()].add(chrom.encode())
    encoded_ids = {snp.encode() for snp in ids}
    digest = hashlib.sha256()
    header = None
    declared = set()
    with path.open("rb") as handle:
        for raw in handle:
            digest.update(raw)
            if header is None:
                if raw.startswith(b"##"):
                    if raw.lower().startswith((b"##reference=", b"##assembly=")):
                        declared.update(
                            ASSEMBLIES[token.decode().lower()]
                            for token in re.findall(rb"GRCh37|GRCh38|hg19|hg38", raw, re.I)
                        )
                    continue
                header = raw.split()
                if header[:5] != [b"#CHROM", b"POS", b"ID", b"REF", b"ALT"]:
                    raise ValueError(f"{path}: expected PVAR #CHROM POS ID REF ALT columns")
                continue
            if not ids:
                continue
            chrom, pos, snp, ref, alt, *_ = raw.split(None, 5)
            near = pos in coordinate_index and chrom.upper().removeprefix(b"CHR") in coordinate_index[pos]
            if snp in encoded_ids or near:
                record = Locus(_chrom(chrom.decode()), int(pos), ref.decode().upper(), alt.decode().upper())
                if snp in encoded_ids:
                    lines_by_id[snp.decode()].append(record)
                if near:
                    identities[record.chromosome, record.position, frozenset((record.ref, record.alt))] += 1
    if header is None or (declared and declared != {build}):
        raise ValueError(f"{path}: missing PVAR header or reference build contradicts the configuration")
    return lines_by_id, identities, digest.hexdigest(), sorted(declared)


def _harmonise(target, records, identities, override):
    if not records:
        return None, "", "", "missing_reference_variant"
    if len(records) != 1:
        return None, "", "", "duplicate_reference_id"
    record = records[0]
    chrom, pos, ea, oa = target
    if (chrom, pos) != (record.chromosome, record.position):
        return None, "", "", "reference_coordinate_mismatch"
    alleles = {record.ref, record.alt}
    if len(alleles) != 2 or not alleles <= BASES:
        return None, "", "", "unsupported_reference_alleles"
    if identities[chrom, pos, frozenset(alleles)] != 1:
        return None, "", "", "duplicate_reference_identity"
    if {ea, oa} == alleles:
        return record, ea, "documented" if override else "direct", ""
    complement = ea.translate(COMPLEMENT)
    if not override and {complement, oa.translate(COMPLEMENT)} == alleles:
        return record, complement, "strand_complement", ""
    return None, "", "", "reference_allele_mismatch"


def _dosages(work, reference_paths, pool, sample_ids, executable):
    """Export reference-allele dosages and verify the exact requested rows and columns."""
    keep, extract, out = (work / name for name in ("keep.txt", "extract.txt", "genotypes"))
    _tsv(keep, ("#FID", "IID"), ({"#FID": fid, "IID": iid} for fid, iid in sorted(sample_ids)))
    extract.write_text("".join(f"{snp}\n" for snp in sorted(pool)), encoding="utf-8")
    # PLINK omits FID internally for IID-only files; the keep file with FID=0
    # matches those samples and the additive export reports their FID as 0.
    command = [executable]
    for ext, path in reference_paths.items():
        command.extend([f"--{ext}", str(path)])
    command.extend(["--keep", str(keep), "--extract", str(extract), "--export", "A", "--out", str(out)])
    _run_plink(command)
    expected = {f"{snp}_{locus.ref}": snp for snp, locus in pool.items()}
    with out.with_suffix(".raw").open(encoding="utf-8") as handle:
        columns = handle.readline().split()
        if columns[:6] != ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"] or (
            len(columns[6:]) != len(expected) or set(columns[6:]) != expected.keys()
        ):
            raise ValueError("PLINK dosage columns or counted REF alleles differ from the QC pool")
        dosage = {}
        for line in handle:
            fields = line.split()
            if len(fields) != len(columns):
                raise ValueError("Malformed PLINK sample row")
            key = fields[0], fields[1]
            if key in dosage:
                raise ValueError("Duplicate PLINK sample ID")
            values = [None if value == "NA" else float(value) for value in fields[6:]]
            if any(value is not None and not 0 <= value <= 2 for value in values):
                raise ValueError("PLINK exported a dosage outside [0, 2]")
            dosage[key] = dict(zip((expected[name] for name in columns[6:]), values))
    if dosage.keys() != sample_ids:
        raise ValueError("PLINK used a different set of sample IDs than requested")
    return dosage, command


def _sample_qc(samples, initial_i, initial_r, dosage, pool_size, threshold):
    sample_audit = {}
    for key in sorted(initial_i):
        s = samples[key]
        observed = sum(value is not None for value in dosage[key].values())
        rate = observed / pool_size
        sample_audit[key] = {
            "FID": s.fid, "IID": s.iid, "PAT": s.pat, "MAT": s.mat, "SuperPop": s.superpop,
            "Population": s.population, "founder": int(s.founder), "observed": observed,
            "call_rate": rate, "initial_reference": int(key in initial_r),
            "reason": "retained" if rate >= threshold else "low_sample_call_rate",
        }
    final_i = {key for key, row in sample_audit.items() if row["reason"] == "retained"}
    return sample_audit, sorted(final_i), sorted(final_i & initial_r)


def _variant_qc(pool, dosage, scoring_ids, reference_ids, threshold):
    result = {}
    for snp in pool:
        i_calls = [dosage[key][snp] for key in scoring_ids if dosage[key][snp] is not None]
        r_calls = [dosage[key][snp] for key in reference_ids if dosage[key][snp] is not None]
        i_rate = len(i_calls) / len(scoring_ids)
        r_rate = len(r_calls) / len(reference_ids)
        ref_frequency = math.fsum(r_calls) / (2 * len(r_calls)) if r_calls else None
        if not r_calls:
            reason = "no_reference_calls"
        elif i_rate < threshold or r_rate < threshold:
            reason = "low_variant_call_rate"
        elif min(r_calls) == max(r_calls):
            reason = "no_dosage_variation_in_reference"
        else:
            reason = ""
        result[snp] = ({
            "I_observed": len(i_calls), "R_observed": len(r_calls),
            "I_call_rate": i_rate, "R_call_rate": r_rate,
            "observed_alleles_in_R": 2 * len(r_calls),
        }, ref_frequency, reason)
    return result


def _ld_pair(a, b, reference_ids, dosage):
    paired = [(dosage[key][a], dosage[key][b]) for key in reference_ids]
    observed = [(x, y) for x, y in paired if x is not None and y is not None]
    if len(observed) >= 2:
        xs, ys = zip(*observed)
        if min(xs) != max(xs) and min(ys) != max(ys):
            return min(1.0, statistics.correlation(xs, ys) ** 2), len(observed)
    return None, len(observed)


def _ld_clump(rows, pool, dosage, reference_ids, threshold, window):
    """Clump each trait/domain independently, then measure residual within-trait LD."""
    cache = {}

    def pair(a, b):
        left, right = pool[a], pool[b]
        distance = abs(left.position - right.position)
        if left.chromosome != right.chromosome or distance > window * 1000:
            return None
        key = tuple(sorted((a, b)))
        if key not in cache:
            cache[key] = _ld_pair(*key, reference_ids, dosage)
        r2, count = cache[key]
        return distance, r2, count

    def priority(row):
        pvalue = _decimal(row["discovery_pvalue"])
        if pvalue is None or not 0 <= pvalue <= 1:
            row["pvalue_status"] = "unusable" if row["discovery_pvalue"] else "missing"
            pvalue = Decimal("Infinity")
        else:
            row["pvalue_status"] = "valid"
        return int(row["domain_rank"]), pvalue, row["variant_key"]

    groups = defaultdict(list)
    for row in rows:
        if row["qc_pass"]:
            groups[row["analysis_id"], row["primary_domain"]].append(row)
    retained = defaultdict(list)
    for (analysis, _), group in sorted(groups.items()):
        indexes = []
        for row in sorted(group, key=priority):
            unresolved = None
            for index in indexes:
                relationship = pair(row["SNP"], index["SNP"])
                if relationship is None:
                    continue
                distance, r2, count = relationship
                details = {
                    "ld_index_snp": index["SNP"], "ld_index_rank": index["domain_rank"],
                    "ld_index_pvalue": index["discovery_pvalue"],
                    "ld_index_variant_key": index["variant_key"],
                    "ld_distance_bp": distance, "ld_r2": r2, "ld_joint_observed": count,
                }
                if r2 is None:
                    unresolved = unresolved or details
                elif r2 >= threshold:
                    row.update(details, reason="ld_clumped")
                    break
            else:
                if unresolved:
                    row.update(unresolved, reason="ld_unevaluable")
                else:
                    row.update(reason="retained")
                    indexes.append(row)
                    retained[analysis].append(row)
    residual = []
    for analysis, loci in sorted(retained.items()):
        for left, right in combinations(loci, 2):
            relationship = pair(left["SNP"], right["SNP"])
            if relationship is None:
                continue
            distance, r2, count = relationship
            residual.append({
                "analysis_id": analysis, "phenotype": left["phenotype"], "snp_a": left["SNP"],
                "snp_b": right["SNP"], "domain_a": left["primary_domain"],
                "domain_b": right["primary_domain"],
                "distance_bp": distance, "r2": r2, "joint_observed": count,
                "status": ("unevaluable" if r2 is None else
                           "above_threshold" if r2 >= threshold else "below_threshold"),
            })
    return retained, residual


def _snapshot(path):
    target = path.resolve(strict=True)
    return target, file_identity(target.stat())


def _variant_rows(analyses, candidates, build, overrides):
    rows, targets = [], {}
    for analysis in analyses:
        for snp, candidate in sorted(candidates.items()):
            effect = analysis.effects.get(snp)
            row = {
                "analysis_id": analysis.id, "phenotype": analysis.settings["phenotype"], "SNP": snp,
                "primary_domain": candidate["PRIMARY_DOMAIN"],
                "domain_rank": int(Decimal(candidate["DOMAIN_RANK"])),
                "biological_priority_score": candidate.get("SNP_PRIORITY_SCORE", ""),
                "verified": int(effect is not None), "qc_pass": 0,
                "phase_b_reasons": "|".join(sorted(analysis.audit_reasons[snp])),
            }
            rows.append(row)
            if effect is None:
                row["reason"] = "no_verified_effect"
                continue
            pvalue = _decimal(effect["discovery_pvalue"])
            weight = _decimal(effect["signed_effect"])
            row.update(
                effect_source_id=effect["effect_source_id"], scientific_key=effect["scientific_key"],
                units=effect["units"], discovery_pvalue=effect["discovery_pvalue"],
                source_build=effect["build"], source_chromosome=effect["chromosome"],
                source_position=effect["position"], source_effect_allele=effect["effect_allele"],
                source_other_allele=effect["other_allele"],
                pvalue_status=("missing" if not effect["discovery_pvalue"] else
                               "valid" if pvalue is not None and 0 <= pvalue <= 1 else "unusable"),
            )
            if weight is None or not math.isfinite(float(weight)) or float(weight) == 0:
                row["reason"] = "invalid_or_zero_weight"
                continue
            key = analysis.id, snp
            target, reason = _target(effect, overrides.get(key), build)
            row.update(reason=reason, weighted_weight=str(weight), equal_weight=1 if weight > 0 else -1)
            if target is not None:
                targets[key] = target
    return rows, targets


def _resolve_pool(rows, targets, overrides, records, identities, build):
    pool = {}
    for row in rows:
        key = row["analysis_id"], row["SNP"]
        if key not in targets:
            continue
        snp = row["SNP"]
        locus, counted, alignment, reason = _harmonise(
            targets[key], records.get(snp, []), identities, overrides.get(key),
        )
        row["reason"] = reason
        if locus is None:
            continue
        pool[snp] = locus
        row.update(variant_key=locus.key(build), build=build, chromosome=locus.chromosome,
                   position=locus.position, ref=locus.ref, alt=locus.alt, counted_allele=counted,
                   harmonisation=alignment,
                   harmonisation_evidence=overrides.get(key, {}).get("verification_evidence", ""))
    return pool


def _apply_variant_qc(rows, metrics):
    for row in rows:
        if row["reason"]:
            continue
        counts, ref_frequency, reason = metrics[row["SNP"]]
        row.update(counts, reason=reason, qc_pass=int(not reason))
        if ref_frequency is not None:
            row["effect_allele_frequency_in_R"] = (
                ref_frequency if row["counted_allele"] == row["ref"] else 1 - ref_frequency
            )


def _file_spec(options, key):
    if options[key] is None:
        return None
    path = Path(options[key])
    return path, path.read_bytes()


def _write_models(stage, rows, analyses, domains, frequencies):
    groups = defaultdict(list)
    for row in rows:
        groups[row["analysis_id"], row["primary_domain"]].append(row)
    model_summary = []
    for analysis in analyses:
        for domain in sorted(domains):
            group = groups[analysis.id, domain]
            retained = sorted((row for row in group if row["reason"] == "retained"),
                              key=lambda row: row["variant_key"])
            status = ("empty" if not retained else "single_snp_limited_comparison" if len(retained) == 1
                      else "eligible")
            model_file = ""
            if retained:
                model_file = f"models/{len(model_summary) + 1:03d}.tsv"
                (stage / "models").mkdir(exist_ok=True)
                _tsv(stage / model_file, VARIANT_FIELDS, retained)
            model_summary.append({
                "analysis_id": analysis.id, "phenotype": analysis.settings["phenotype"],
                "primary_domain": domain, "candidates": len(group),
                "verified": sum(row["verified"] for row in group),
                "qc_passing": sum(row["qc_pass"] for row in group),
                "retained": len(retained), "status": status, "model_file": model_file,
            })
    _tsv(stage / "model_summary.tsv",
         ("analysis_id", "phenotype", "primary_domain", "candidates", "verified", "qc_passing",
          "retained", "status", "model_file"), model_summary)
    kept = sorted((row for row in rows if row["reason"] == "retained"),
                  key=lambda row: (row["analysis_id"], row["primary_domain"], row["variant_key"]))
    keys = {(row["analysis_id"], row["variant_key"]) for row in kept}
    if len(keys) != len(kept):
        raise RuntimeError("Shared scoring variants contain duplicate keys within an analysis")
    _tsv(stage / "eligible_variants.tsv", VARIANT_FIELDS, kept)
    retained_by_analysis = defaultdict(set)
    by_snp = {}
    for row in kept:
        snp = row["SNP"]
        retained_by_analysis[row["analysis_id"]].add(row["variant_key"])
        by_snp[snp] = row
    _tsv(stage / "shared_variants.tsv", ("analysis_a", "analysis_b", "shared_count", "variant_keys"), (
        {"analysis_a": a.id, "analysis_b": b.id, "shared_count": len(shared),
         "variant_keys": "|".join(sorted(shared))}
        for a, b in combinations(analyses, 2)
        for shared in [retained_by_analysis[a.id] & retained_by_analysis[b.id]]
    ))
    _tsv(stage / "reference_frequencies.afreq", ("#CHROM", "ID", "REF", "ALT", "ALT_FREQS", "OBS_CT"), (
        {"#CHROM": row["chromosome"], "ID": snp, "REF": row["ref"], "ALT": row["alt"],
         "ALT_FREQS": 1 - frequencies[snp][1], "OBS_CT": row["observed_alleles_in_R"]}
        for snp, row in sorted(by_snp.items())
    ))
    return kept


def run_score_eligibility(
    candidates_path: Path, effects_dirs: list[Path], output: Path, settings_path: Path | None = None,
) -> dict:
    """Publish a Phase C checkpoint, including audits when a score pair is ineligible."""
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new Step 11 output directory: {output}")
    if not effects_dirs:
        raise ValueError("Step 11 requires at least one curated Step 10 effects directory")
    options, options_hash = _read_options(settings_path)
    build = options["reference_build"]
    prefix = Path(options["reference_prefix"])
    candidate_bytes = candidates_path.read_bytes()
    candidate_hash = _sha(candidate_bytes)
    candidates = _read_candidates(candidate_bytes, candidates_path)
    analyses = sorted(
        (_load_analysis(folder, candidates, candidate_hash) for folder in effects_dirs), key=lambda a: a.id,
    )
    if len({analysis.id for analysis in analyses}) != len(analyses):
        raise ValueError("Step 11 requires distinct discovery analysis IDs")
    domains = set(options["domains"])
    if {row["PRIMARY_DOMAIN"] for row in candidates.values()} - domains:
        raise ValueError("Step 11 domains must include all domains in Step 7")

    scoring, reference, evidence = (_file_spec(options, key) for key in (
        "scoring_samples", "reference_samples", "harmonisation",
    ))
    overrides = _read_overrides(evidence, analyses, build)
    rows, targets = _variant_rows(analyses, candidates, build, overrides)
    paths = {ext: Path(f"{prefix}.{ext}") for ext in ("pgen", "pvar", "psam")}
    snapshots = {ext: _snapshot(path) for ext, path in paths.items()}
    psam_bytes = snapshots["psam"][0].read_bytes()
    samples = read_samples(psam_bytes, paths["psam"])
    initial_i, initial_r = requested_samples(samples, scoring, reference)
    records, duplicates, pvar_hash, declared = _scan_pvar(
        snapshots["pvar"][0], {snp for _, snp in targets},
        {target[:2] for target in targets.values()}, build,
    )
    pool = _resolve_pool(rows, targets, overrides, records, duplicates, build)
    with snapshots["pgen"][0].open("rb") as handle:
        pgen_hash = sha256_file(handle)

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".phase-c-", dir=output.parent) as scratch:
        work = Path(scratch)
        stage = work / "checkpoint"
        stage.mkdir()
        sample_audit, final_i, final_r, frequencies, residual = {}, [], [], {}, []
        command, plink_version = None, None
        if not pool:
            status = "empty_qc_pool"
        else:
            plink = config.PLINK2_EXECUTABLE
            plink_version = _run_plink([plink, "--version"]).stdout.strip()
            if not plink_version.startswith("PLINK v2"):
                raise ValueError(f"Expected PLINK 2, found {plink_version}")
            dosage, command = _dosages(work, {ext: entry[0] for ext, entry in snapshots.items()},
                                       pool, initial_i, plink)
            sample_audit, final_i, final_r = _sample_qc(
                samples, initial_i, initial_r, dosage, len(pool), options["sample_call_rate"],
            )
            if len(final_r) < 2:
                status = "insufficient_reference_samples"
                for row in rows:
                    if not row["reason"]:
                        row["reason"] = status
            else:
                frequencies = _variant_qc(pool, dosage, final_i, final_r, options["variant_call_rate"])
                _apply_variant_qc(rows, frequencies)
                retained, residual = _ld_clump(
                    rows, pool, dosage, final_r, options["ld_r2"], options["ld_window_kb"],
                )
                status = "eligibility_complete" if retained else "no_eligible_variants"

        retained = _write_models(stage, rows, analyses, domains, frequencies)
        _tsv(stage / "eligibility_audit.tsv", AUDIT_FIELDS, rows)
        pool_columns = ("SNP", "variant_key", "chromosome", "position", "ref", "alt")
        _tsv(stage / "sample_qc_pool.tsv", pool_columns, (
            {"SNP": snp, "variant_key": locus.key(build), "chromosome": locus.chromosome,
             "position": locus.position, "ref": locus.ref, "alt": locus.alt}
            for snp, locus in sorted(pool.items())
        ))
        _tsv(stage / "sample_qc_audit.tsv", (*SAMPLE_FIELDS, "initial_reference", "reason"),
             sample_audit.values())
        _tsv(stage / "selected_samples.tsv", SAMPLE_FIELDS, (sample_audit[key] for key in final_i))
        _tsv(stage / "reference_samples.tsv", SAMPLE_FIELDS, (sample_audit[key] for key in final_r))
        _tsv(stage / "residual_ld.tsv",
             ("analysis_id", "phenotype", "snp_a", "snp_b", "domain_a", "domain_b", "distance_bp",
              "r2", "joint_observed", "status"), residual)
        if any(_snapshot(path) != snapshots[ext] for ext, path in paths.items()):
            raise RuntimeError("Reference files changed during Step 11")
        hashes = {"psam": _sha(psam_bytes), "pvar": pvar_hash, "pgen": pgen_hash}
        metadata = {
            "status": status,
            "step7_sha256": candidate_hash,
            "step11_settings_sha256": options_hash,
            "settings": options,
            "analyses": {a.id: {"settings": a.settings, "input_hashes": a.hashes} for a in analyses},
            "reference": {
                ext: {"path": str(snapshots[ext][0]), "sha256": hashes[ext], "size": snapshots[ext][1][2]}
                for ext in paths
            },
            "reference_build_in_pvar": declared,
            "sample_lists_sha256": {
                key: _sha(spec[1]) if spec else None
                for key, spec in (("scoring", scoring), ("reference", reference))
            },
            "harmonisation_evidence_sha256": _sha(evidence[1]) if evidence else None,
            "initial_scoring_count": len(initial_i), "initial_reference_count": len(initial_r),
            "scoring_count": len(final_i), "reference_count": len(final_r),
            "sample_qc_pool_count": len(pool), "retained_model_variant_count": len(retained),
            "reasons": dict(Counter(row["reason"] for row in rows)),
            "plink_version": plink_version, "plink_command": command,
            "ld_measure": "pairwise-complete unphased dosage Pearson r-squared",
            "ld_unevaluable_policy": (
                "exclude lower-priority variant if LD with a retained in-domain variant is unresolved"
            ),
            "dosage_policy": (
                "observed dosage or diploid hardcall; mean imputation uses 2 * counted-allele frequency in R"
            ),
            "outputs_sha256": {
                str(p.relative_to(stage)): _sha(p.read_bytes())
                for p in sorted(stage.rglob("*")) if p.is_file()
            },
        }
        (stage / "upstream_manifest.json").write_text(
            json.dumps(metadata, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8",
        )
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"Use a new Step 11 output directory: {output}")
        os.rename(stage, output)
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, default=config.STEP7_OUTPUT)
    parser.add_argument("--effects-input", type=Path, action="append", required=True)
    parser.add_argument("--eligibility-output", type=Path, required=True)
    parser.add_argument("--eligibility-config", type=Path)
    args = parser.parse_args()
    metadata = run_score_eligibility(
        args.candidates, args.effects_input, args.eligibility_output, args.eligibility_config,
    )
    print(f"Step 11 status: {metadata['status']}")


if __name__ == "__main__":
    main()
