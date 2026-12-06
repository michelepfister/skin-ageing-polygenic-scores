"""Step 10: discover candidate associations and curate effects for one chosen GWAS."""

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
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

from pipeline import config
from pipeline.utils import file_identity, sha256_file

CATALOG_CONTEXT = ("DISEASE/TRAIT", "PUBMEDID", "STUDY", "INITIAL SAMPLE SIZE")
CATALOG_COLUMNS = (
    *CATALOG_CONTEXT,
    "SNPS",
    "OR or BETA",
    "95% CI (TEXT)",
    "STRONGEST SNP-RISK ALLELE",
    "CHR_ID",
    "CHR_POS",
    "P-VALUE",
)
PRIORITISATION_CONTEXT = {
    "DISEASE_TRAIT": "DISEASE/TRAIT",
    "PUBMEDID": "PUBMEDID",
    "STUDY": "STUDY",
    "CHR_ID": "CHR_ID",
    "CHR_POS": "CHR_POS",
    "STRONGEST_SNP_RISK_ALLELE": "STRONGEST SNP-RISK ALLELE",
}
EFFECT_COLUMNS = ("rsid", "chromosome", "base_pair_location", "effect_allele", "other_allele", "p_value")
EFFECT_FIELDS = {"signed_beta": "beta", "log_odds_beta": "beta", "odds_ratio": "odds_ratio"}
RSID = re.compile(r"\brs[0-9]+\b", re.ASCII)
DNA = re.compile(r"[ACGT]+", re.ASCII)


def _json(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False)


def _sha(value):
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def _number(value):
    try:
        number = Decimal(value)
    except (InvalidOperation, TypeError):
        return None
    return number if number.is_finite() else None


def _historical_pvalue_matches(candidate, prior):
    if candidate == prior:
        return True
    left, right = _number(candidate), _number(prior)
    # Older Step 7 artifacts passed p-values through binary floating point.
    # The original Step 1 value still controls the exact raw-record lookup.
    return left is not None and right is not None and 0 <= left <= 1 and 0 <= right <= 1 and (
        math.isclose(float(left), float(right), rel_tol=1e-14)
    )


def _scan(path, required, keep):
    """Parse and hash the same source. Record malformed rows before filtering."""
    records, malformed = [], []
    with path.open("rb") as source:
        initial = file_identity(os.fstat(source.fileno()))
        digest = sha256_file(source)
        source.seek(0)
        binary = gzip.GzipFile(fileobj=source) if path.suffix == ".gz" else source
        with io.TextIOWrapper(binary, encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader, [])
            if len(header) != len(set(header)) or set(required) - set(header):
                missing = sorted(set(required) - set(header))
                raise ValueError(f"{path} has duplicate headers or lacks columns: {missing}")
            record_number = 0
            while True:
                try:
                    values = next(reader)
                except StopIteration:
                    break
                except csv.Error as exc:
                    raise ValueError(f"{path} line {reader.line_num}: {exc}") from exc
                if not values:
                    continue
                record_number += 1
                if len(values) != len(header):
                    malformed.append(
                        {
                            "record_number": record_number,
                            "reason": "wrong_field_count",
                            "raw_record": _json(values),
                        }
                    )
                    continue
                row = dict(zip(header, values))
                if keep(row):
                    identifier = _sha(f"{digest}:{record_number}:{_json(row)}")
                    records.append((identifier, record_number, row))
            if file_identity(os.fstat(source.fileno())) != initial:
                raise ValueError(f"Source changed during the read: {path}")
    return records, malformed, digest


def _table(path, columns, key):
    records, malformed, digest = _scan(path, (*columns, key), lambda _: True)
    table = {row[key]: row for _, _, row in records}
    if malformed or len(table) != len(records) or "" in table:
        raise ValueError(f"{path} contains malformed rows or missing/duplicate {key}")
    return table, digest


def _inputs(candidates_path, ledger_path, catalog_path, step1_path):
    candidates, candidate_hash = _table(candidates_path, ("PRIMARY_DOMAIN", "DOMAIN_RANK"), "SNP")
    if not candidates or any(
        not RSID.fullmatch(snp) or not row["PRIMARY_DOMAIN"].strip() for snp, row in candidates.items()
    ):
        raise ValueError("Step 7 must contain unique rsIDs with primary domains")
    ledger, ledger_hash = _table(ledger_path, CATALOG_COLUMNS, "GWAS_ASSOCIATION_ID")
    catalog, malformed, catalog_hash = _scan(
        catalog_path,
        CATALOG_COLUMNS,
        lambda row: bool(candidates.keys() & RSID.findall(row["SNPS"])),
    )
    historical = {}
    hashes = {"step7_sha256": candidate_hash, "ledger_sha256": ledger_hash, "catalog_sha256": catalog_hash}
    if any(not row.get("GWAS_ASSOCIATION_ID") for row in candidates.values()):
        historical, hashes["step1_sha256"] = _table(
            step1_path, (*PRIORITISATION_CONTEXT, "GWAS_P_VALUE"), "SNP"
        )

    by_snp = defaultdict(list)
    for record in catalog:
        for snp in candidates.keys() & RSID.findall(record[2]["SNPS"]):
            by_snp[snp].append(record)
    provenance = {}
    for snp, candidate in candidates.items():
        identifier = candidate.get("GWAS_ASSOCIATION_ID", "")
        if identifier:
            row = ledger.get(identifier)
            if (
                row is None
                or snp not in RSID.findall(row["SNPS"])
                or any(
                    candidate[field] != row[catalog_field]
                    for field, catalog_field in PRIORITISATION_CONTEXT.items()
                    if field in candidate
                )
                or candidate.get("GWAS_P_VALUE_RAW", candidate.get("GWAS_P_VALUE", row["P-VALUE"]))
                != row["P-VALUE"]
            ):
                raise ValueError(
                    f"Step 7 prioritisation association does not match the Step 1 ledger for {snp}"
                )
            provenance[snp] = (identifier, "ledger_match", "")
            continue
        prior = historical.get(snp)
        if prior is None or any(
            candidate[field] != prior.get(field)
            for field in (
                "PRIMARY_DOMAIN",
                "GENE(S)",
            )
            if field in candidate
        ):
            raise ValueError(f"Historical Step 7 record does not match the Step 1 SNP table for {snp}")
        if "GWAS_P_VALUE" in candidate and not _historical_pvalue_matches(
            candidate["GWAS_P_VALUE"], prior["GWAS_P_VALUE"],
        ):
            raise ValueError(f"Historical Step 7 p-value does not match the Step 1 SNP table for {snp}")
        matches = [
            record
            for record in by_snp[snp]
            if prior["GWAS_P_VALUE"] == record[2]["P-VALUE"]
            and all(
                prior[field] == record[2][catalog_field]
                for field, catalog_field in PRIORITISATION_CONTEXT.items()
            )
        ]
        if len(matches) == 1:
            provenance[snp] = (matches[0][0], "historical_context_match", "")
        else:
            provenance[snp] = ("", "unresolved_historical_context", _json([record[0] for record in matches]))
    return candidates, catalog, provenance, malformed, hashes


def _coverage(candidates, catalog):
    groups = defaultdict(lambda: [set(), set(), set()])
    for _, _, row in catalog:
        rsids = candidates.keys() & RSID.findall(row["SNPS"])
        key = tuple(row[column] for column in CATALOG_CONTEXT)
        groups[key][0].update(rsids)
        snp = row["SNPS"].strip()
        if snp in rsids:
            groups[key][1].add(snp)
            effect = _number(row["OR or BETA"])
            if effect is not None and effect != 0:
                groups[key][2].add(snp)
    for key, (matched, single, numeric) in sorted(
        groups.items(), key=lambda item: (-len(item[1][0]), item[0])
    ):
        yield {
            **dict(zip(CATALOG_CONTEXT, key)),
            "matched_snps": len(matched),
            "single_snp_matches": len(single),
            "numeric_nonzero_single_snp_matches": len(numeric),
            "matched_by_primary_domain": _json(
                dict(Counter(candidates[snp]["PRIMARY_DOMAIN"] for snp in matched))
            ),
            "numeric_by_primary_domain": _json(
                dict(Counter(candidates[snp]["PRIMARY_DOMAIN"] for snp in numeric))
            ),
        }


def _load_analysis(settings_path):
    raw = settings_path.read_bytes()
    settings = json.loads(raw)
    required = (
        "analysis_id",
        "phenotype",
        "higher_phenotype_means",
        "ancestry",
        "build",
        "units",
        "model",
        "effect_type",
        "source_file",
        "source_sha256",
        "source_url",
        "verification_evidence",
    )
    if not isinstance(settings, dict) or any(
        not isinstance(settings.get(field), str) or not settings[field].strip() for field in required
    ):
        raise ValueError(f"Analysis settings must specify nonempty values for {', '.join(required)}")
    if settings["model"] != "additive_per_allele" or settings["effect_type"] not in EFFECT_FIELDS:
        raise ValueError("Expected additive_per_allele with signed_beta, log_odds_beta or odds_ratio")
    if settings["build"] not in {"GRCh37", "GRCh38"}:
        raise ValueError("Provide the assembly documented by the effect source as GRCh37 or GRCh38")
    if settings["effect_type"] in {"log_odds_beta", "odds_ratio"} and settings["units"] != "log_odds":
        raise ValueError("Logistic effects must use log_odds as the output units")
    if not re.fullmatch(r"[0-9a-f]{64}", settings["source_sha256"]):
        raise ValueError("source_sha256 must identify the exact original or harmonised file reviewed")
    catalog_match = settings.get("catalog_match")
    if catalog_match is not None and (
        not isinstance(catalog_match, dict)
        or set(catalog_match) != set(CATALOG_CONTEXT)
        or any(not isinstance(catalog_match[key], str) for key in CATALOG_CONTEXT)
        or catalog_match["DISEASE/TRAIT"] != settings["phenotype"]
    ):
        raise ValueError(
            "catalog_match must specify the exact phenotype, PMID, title and initial sample string"
        )
    return settings, hashlib.sha256(raw).hexdigest()


def _validated_effect(row, kind):
    chrom = row["chromosome"].strip().upper().removeprefix("CHR")
    pos = row["base_pair_location"].strip()
    if (
        chrom not in {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
        or not re.fullmatch(r"[0-9]+", pos)
        or int(pos) <= 0
    ):
        return {}, "invalid_source_coordinates"
    ea, oa = (row[column].strip().upper() for column in ("effect_allele", "other_allele"))
    if ea == oa or not DNA.fullmatch(ea) or not DNA.fullmatch(oa):
        return {}, "invalid_or_ambiguous_alleles"
    pvalue_text = row["p_value"].strip()
    pvalue = _number(pvalue_text)
    if pvalue_text and (pvalue is None or not 0 <= pvalue <= 1):
        return {}, "invalid_discovery_pvalue"
    value = _number(row[EFFECT_FIELDS[kind]])
    if value is None or (kind == "odds_ratio" and value <= 0):
        return {}, "invalid_effect_value"
    if kind == "odds_ratio":
        value = value.ln()
    if value == 0:
        return {}, "zero_signed_effect"
    if not math.isfinite(float(value)) or float(value) == 0:
        return {}, "effect_outside_supported_numeric_range"
    frequency_text = row.get("effect_allele_frequency", "").strip()
    frequency = _number(frequency_text)
    if frequency_text and (frequency is None or not 0 <= frequency <= 1):
        return {}, "invalid_effect_allele_frequency"
    fields = {
        "chromosome": chrom,
        "position": int(pos),
        "effect_allele": ea,
        "other_allele": oa,
        "signed_effect": _decimal_text(value),
        "direction": "increase" if value > 0 else "decrease",
        "discovery_pvalue": "" if pvalue is None else _decimal_text(pvalue),
        "effect_allele_frequency": "" if frequency is None else _decimal_text(frequency),
    }
    return fields, ""


def _decimal_text(value):
    """Canonicalise equal decimals without rounding or underflow."""
    if value.is_zero():
        return "0"
    sign, digits, exponent = value.as_tuple()
    coefficient = "".join(map(str, digits))
    significant = coefficient.rstrip("0")
    return f"{'-' if sign else ''}{significant}E{exponent + len(coefficient) - len(significant)}"


def _curate(settings, records, candidates, provenance):
    by_snp = defaultdict(list)
    kind = settings["effect_type"]
    for identifier, record_number, raw in records:
        snps = candidates.keys() & RSID.findall(raw["rsid"])
        for snp in snps:
            if raw["rsid"].strip() != snp:
                fields, reason = {}, "non_single_snp"
            elif any(
                key in raw and raw[key].strip() != settings[key]
                for key in (
                    "analysis_id",
                    "phenotype",
                    "build",
                    "ancestry",
                    "units",
                    "model",
                    "effect_type",
                )
            ):
                fields, reason = {}, "incompatible_source_analysis"
            else:
                fields, reason = _validated_effect(raw, kind)
            prioritisation_id, lineage, alternatives = provenance[snp]
            key = _sha(_json([settings["analysis_id"], settings["build"], snp, fields])) if fields else ""
            by_snp[snp].append(
                {
                    "SNP": snp,
                    "primary_domain": candidates[snp]["PRIMARY_DOMAIN"],
                    "analysis_id": settings["analysis_id"],
                    "phenotype": settings["phenotype"],
                    "higher_phenotype_means": settings["higher_phenotype_means"],
                    "ancestry": settings["ancestry"],
                    "build": settings["build"],
                    "units": settings["units"],
                    "model": settings["model"],
                    "effect_type": kind,
                    "source_url": settings["source_url"],
                    "source_sha256": settings["source_sha256"],
                    "verification_evidence": settings["verification_evidence"],
                    "prioritisation_association_id": prioritisation_id,
                    "prioritisation_status": lineage,
                    "prioritisation_alternatives": alternatives,
                    "effect_source_id": identifier,
                    "effect_source_row": record_number,
                    "scientific_key": key,
                    **fields,
                    "reason": reason,
                    "raw_record": _json(raw),
                }
            )
    selected, audit, counts = [], [], Counter()
    for snp, candidate in sorted(candidates.items()):
        rows = sorted(by_snp[snp], key=lambda row: (row["raw_record"], row["effect_source_row"]))
        usable = [row for row in rows if not row["reason"]]
        keys = {row["scientific_key"] for row in usable}
        if len(keys) == 1 and provenance[snp][0]:
            winner, *duplicates = usable
            winner["reason"] = "selected"
            selected.append(winner)
            counts[winner["primary_domain"]] += 1
            for duplicate in duplicates:
                duplicate["reason"] = "duplicate_scientific_association"
        else:
            for row in usable:
                row["reason"] = "conflicting_source_effects" if len(keys) > 1 else "unresolved_prioritisation"
        if not rows:
            identifier, lineage, alternatives = provenance[snp]
            rows = [
                {
                    "SNP": snp,
                    "primary_domain": candidate["PRIMARY_DOMAIN"],
                    "analysis_id": settings["analysis_id"],
                    "phenotype": settings["phenotype"],
                    "prioritisation_association_id": identifier,
                    "prioritisation_status": lineage,
                    "prioritisation_alternatives": alternatives,
                    "reason": "no_effect_in_discovery_source",
                }
            ]
        audit.extend(rows)
    return selected, audit, counts


def _write_tsv(path, rows, columns=()):
    with path.open("w", encoding="utf-8", newline="") as file:
        fields = list(dict.fromkeys([*columns, *(key for row in rows for key in row)]))
        writer = csv.DictWriter(file, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_gwas_effects(candidates, ledger, catalog, step1, output, settings_path=None):
    """Write Catalog coverage, and optionally curate a configured effect source."""
    if output.exists():
        raise FileExistsError(f"Use a new output directory: {output}")
    settings = settings_hash = None
    if settings_path:
        settings, settings_hash = _load_analysis(settings_path)
    candidates, records, provenance, malformed, hashes = _inputs(candidates, ledger, catalog, step1)
    coverage = list(_coverage(candidates, records))
    domains = Counter(row["PRIMARY_DOMAIN"] for row in candidates.values())
    metadata = {
        **hashes,
        "candidates": len(candidates),
        "candidate_counts_by_domain": dict(domains),
        "ledger_lineage": dict(Counter(status for _, status, _ in provenance.values())),
        "catalog_malformed_records": len(malformed),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "output"
        stage.mkdir()
        _write_tsv(stage / "catalog_coverage.tsv", coverage, CATALOG_CONTEXT)
        _write_tsv(
            stage / "malformed_catalog_records.tsv", malformed, ("record_number", "reason", "raw_record")
        )
        _write_tsv(
            stage / "prioritisation_lineage.tsv",
            [
                {
                    "SNP": snp,
                    "primary_domain": candidates[snp]["PRIMARY_DOMAIN"],
                    "prioritisation_association_id": ids,
                    "status": status,
                    "alternative_association_ids": alternatives,
                }
                for snp, (ids, status, alternatives) in sorted(provenance.items())
            ],
        )
        if settings:
            kind = settings["effect_type"]
            source_path = settings_path.parent / settings["source_file"]
            effects, skipped, source_hash = _scan(
                source_path,
                (*EFFECT_COLUMNS, EFFECT_FIELDS[kind]),
                lambda row: bool(candidates.keys() & RSID.findall(row["rsid"])),
            )
            if source_hash != settings["source_sha256"]:
                raise ValueError("Effect source SHA256 does not match the reviewed settings")
            selected, audit, counts = _curate(settings, effects, candidates, provenance)
            _write_tsv(
                stage / "verified_effects.tsv",
                selected,
                (
                    "SNP",
                    "primary_domain",
                    "analysis_id",
                    "phenotype",
                    "build",
                    "chromosome",
                    "position",
                    "effect_allele",
                    "other_allele",
                    "signed_effect",
                    "units",
                    "direction",
                ),
            )
            _write_tsv(stage / "effect_associations.tsv", audit)
            _write_tsv(
                stage / "malformed_effect_records.tsv", skipped, ("record_number", "reason", "raw_record")
            )
            match = settings.get("catalog_match")
            if match:
                _write_tsv(
                    stage / "catalog_alternatives.tsv",
                    [
                        {
                            "catalog_association_id": identifier,
                            "source_row": number,
                            "reason": "catalog_record_requires_independent_verification",
                            **row,
                        }
                        for identifier, number, row in records
                        if all(row[key] == value for key, value in match.items())
                    ],
                    ("catalog_association_id", "source_row"),
                )
            metadata.update(
                status="effects_curated" if selected else "no_verified_effects",
                analysis=settings,
                settings_sha256=settings_hash,
                verified_effects=len(selected),
                verified_counts_by_domain={domain: counts[domain] for domain in sorted(domains)},
                effect_audit_reasons=dict(Counter(row["reason"] for row in audit)),
                malformed_effect_records=len(skipped),
            )
        else:
            metadata["status"] = "awaiting_analysis_choice"
        (stage / "effect_manifest.json").write_text(_json(metadata) + "\n", encoding="utf-8")
        if output.exists():
            raise FileExistsError(f"Use a new output directory: {output}")
        stage.rename(output)
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, default=config.STEP7_OUTPUT)
    parser.add_argument("--ledger", type=Path, default=config.STEP1_ASSOCIATIONS)
    parser.add_argument("--catalog", type=Path, default=config.GWAS_CATALOG_FILE)
    parser.add_argument("--step1", type=Path, default=config.STEP1_OUTPUT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--score-config", type=Path, help="JSON specifying one reviewed discovery analysis")
    args = parser.parse_args()
    try:
        metadata = run_gwas_effects(
            args.candidates, args.ledger, args.catalog, args.step1, args.output, args.score_config
        )
    except (OSError, ValueError) as exc:
        parser.exit(1, f"Step 10 error: {exc}\n")
    print(_json(metadata))


if __name__ == "__main__":
    main()
