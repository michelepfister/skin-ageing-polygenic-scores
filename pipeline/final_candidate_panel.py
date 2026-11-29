"""Step 09: final candidate-panel assembly and QC after domain-specific LD clumping.

Only Step 08 LD-retained SNPs enter the high-confidence panel. Every input SNP
remains in the audit, with original evidence and ranking fields unchanged.
This stage does not recalculate evidence, LD or PRS effect-size weights.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import re
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.ld_clumping import LD_COLUMNS, ld_manifest_path, validate_ld_parameters
from pipeline.ld_clumping import validate_input as order_biological_evidence
from pipeline.utils import ensure_parent_dir, get_logger

logger = get_logger(__name__)

FINAL_PANEL_COLUMNS = [
    "FINAL_PANEL_STATUS", "FINAL_PANEL_REASON", "FINAL_DOMAIN_RANK", "FINAL_DOMAIN_SIZE",
]
STATUS_MAP = {
    "retained": "included",
    "clumped": "excluded_ld_redundant",
    "missing_reference": "unresolved_missing_reference",
    "ambiguous_reference": "unresolved_ambiguous_reference",
    "unevaluable_reference": "unresolved_unevaluable_reference",
}
_REASONS = {
    "retained": "LD-retained domain representative",
    "missing_reference": (
        "LD could not be evaluated: SNP was not found as a unique variant in the selected LD reference panel"
    ),
    "ambiguous_reference": (
        "rsID maps to multiple LD reference records and cannot be uniquely resolved "
        "from available Step 07/08 metadata"
    ),
    "unevaluable_reference": (
        "Reference match exists, but LD could not be evaluated "
        "(e.g. monomorphic or otherwise unevaluable in founder/reference data)"
    ),
}
INCLUSION_POLICY = (
    "Only Step 08 LD-retained SNPs are included in the high-confidence final candidate panel. "
    "Missing, ambiguous, and LD-unevaluable reference variants remain unresolved "
    "and are not interpreted as biologically invalid."
)
PRS_NOTE = "SNP_PRIORITY_SCORE is a biological prioritization score and is not a PRS effect-size weight."


def _blank(values: pd.Series) -> pd.Series:
    return values.isna() | values.astype(str).str.strip().eq("")


def _require(condition: pd.Series, message: str, frame: pd.DataFrame) -> None:
    """Report the offending IDs when a row-level validation fails."""
    invalid = ~condition.fillna(False)
    if invalid.any():
        raise ValueError(f"{message}; SNPs: {', '.join(frame.loc[invalid, 'SNP'])}")


def _numeric(values: pd.Series, column: str, frame: pd.DataFrame) -> pd.Series:
    try:
        result = pd.to_numeric(values, errors="raise")
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Clumped {column} must be numeric") from exc
    _require(result.notna() & ~result.isin([float("inf"), -float("inf")]),
             f"Clumped {column} must be present and finite", frame)
    return result


def validate_input(
    frame: pd.DataFrame, *, r2_threshold: float, window_kb: float,
) -> pd.DataFrame:
    """Validate the Step 08 contract and reuse its ordering without changing values."""
    validate_ld_parameters(r2_threshold, window_kb)
    if not frame.columns.is_unique:
        raise ValueError("Step 08 column names must be unique")
    required = ["SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK", *LD_COLUMNS]
    missing = [column for column in required if column not in frame]
    if missing:
        raise ValueError(f"Missing required Step 08 columns: {', '.join(missing)}")
    if set(FINAL_PANEL_COLUMNS).intersection(frame.columns):
        raise ValueError("Expected Step 08 input without existing final-panel metadata columns")
    unknown = ~frame.LD_STATUS.isin(STATUS_MAP)
    if unknown.any():
        raise ValueError(f"Unknown Step 08 LD_STATUS: {frame.loc[unknown, 'LD_STATUS'].tolist()}")

    # The Step 08 helper validates biological keys and sorts numeric copies,
    # including Decimal keys for tiny GWAS p-values. Feed it only Step 07 fields
    # and apply its SNP order to the complete, untouched Step 08 table.
    try:
        biological = order_biological_evidence(frame.drop(columns=LD_COLUMNS))
    except ValueError as exc:
        raise ValueError(f"Invalid Step 08 biological metadata: {exc}") from exc
    ordered = frame.set_index("SNP", drop=False).loc[biological.SNP].reset_index(drop=True).copy()
    matches = ordered.LD_REFERENCE_MATCH.astype(str).map({"True": True, "False": False})
    _require(matches.notna(), "LD_REFERENCE_MATCH must be True or False", ordered)
    expected_match = ordered.LD_STATUS.isin(["retained", "clumped", "unevaluable_reference"])
    _require(matches.eq(expected_match), "LD_REFERENCE_MATCH contradicts LD_STATUS", ordered)

    retained = ordered.loc[ordered.LD_STATUS.eq("retained")]
    _require(retained.LD_INDEX_SNP.eq(retained.SNP), "Retained LD_INDEX_SNP must equal SNP", retained)
    non_clumped = ordered.loc[~ordered.LD_STATUS.eq("clumped")]
    for column in ("LD_R2", "LD_DISTANCE_BP"):
        _require(_blank(non_clumped[column]), f"{column} must be empty for non-clumped SNPs", non_clumped)
    unresolved = ordered.loc[~ordered.LD_STATUS.isin(["retained", "clumped"])]
    _require(_blank(unresolved.LD_INDEX_SNP), "Unresolved LD_INDEX_SNP must be empty", unresolved)

    clumped = ordered.loc[ordered.LD_STATUS.eq("clumped")]
    _require(~_blank(clumped.LD_INDEX_SNP), "Clumped LD_INDEX_SNP must be present", clumped)
    r2 = _numeric(clumped.LD_R2, "LD_R2", clumped)
    _require(r2.between(r2_threshold, 1),
             f"Clumped LD_R2 must be in [{r2_threshold:g}, 1]", clumped)
    distance = _numeric(clumped.LD_DISTANCE_BP, "LD_DISTANCE_BP", clumped)
    _require(distance.between(0, window_kb * 1000) & distance.mod(1).eq(0),
             "Clumped LD_DISTANCE_BP must be a nonnegative integer within the configured LD window", clumped)
    retained_domains = retained.set_index("SNP").PRIMARY_DOMAIN
    _require(clumped.LD_INDEX_SNP.map(retained_domains).eq(clumped.PRIMARY_DOMAIN),
             "Clumped LD_INDEX_SNP must reference a retained SNP in the same PRIMARY_DOMAIN", clumped)
    positions = pd.Series(ordered.index, index=ordered.SNP)
    _require(clumped.LD_INDEX_SNP.map(positions).lt(clumped.index.to_series()),
             "Clumped LD_INDEX_SNP must precede its SNP in biological priority order", clumped)
    return ordered


def _counts(frame: pd.DataFrame) -> dict[str, int]:
    counts = {status: int(frame.FINAL_PANEL_STATUS.eq(status).sum()) for status in STATUS_MAP.values()}
    counts["total"] = len(frame)
    counts["unresolved"] = sum(count for status, count in counts.items() if status.startswith("unresolved_"))
    return counts


def _check_invariants(source: pd.DataFrame, panel: pd.DataFrame, audit: pd.DataFrame) -> None:
    counts = _counts(audit)
    if (len(audit) != len(source) or set(audit.SNP) != set(source.SNP)
            or sum(counts[status] for status in STATUS_MAP.values()) != len(source)):
        raise RuntimeError(
            "Step 09 row-count invariant failed: every Step 08 SNP must appear once in the audit"
        )
    if (len(panel) != counts["included"] or not panel.LD_STATUS.eq("retained").all()
            or set(panel.SNP) != set(source.loc[source.LD_STATUS.eq("retained"), "SNP"])):
        raise RuntimeError("Step 09 panel invariant failed: include exactly the Step 08 retained SNPs")


def build_final_candidate_panel(
    frame: pd.DataFrame, *, r2_threshold: float | None = None,
    window_kb: float | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the clean panel and full audit; original rankings remain unchanged."""
    audit = validate_input(
        frame, r2_threshold=config.LD_R2_THRESHOLD if r2_threshold is None else r2_threshold,
        window_kb=config.LD_WINDOW_KB if window_kb is None else window_kb,
    )
    audit["FINAL_PANEL_STATUS"] = audit.LD_STATUS.map(STATUS_MAP)
    audit["FINAL_PANEL_REASON"] = audit.LD_STATUS.map(_REASONS)
    clumped = audit.LD_STATUS.eq("clumped")
    audit.loc[clumped, "FINAL_PANEL_REASON"] = audit.loc[clumped, "LD_INDEX_SNP"].map(
        lambda snp: f"Excluded because it is in LD with higher-priority retained index SNP {snp}"
    )
    included = audit.FINAL_PANEL_STATUS.eq("included")
    groups = audit.loc[included].groupby("PRIMARY_DOMAIN", sort=False)
    audit["FINAL_DOMAIN_RANK"] = pd.Series(pd.NA, index=audit.index, dtype="Int64")
    audit["FINAL_DOMAIN_SIZE"] = pd.Series(pd.NA, index=audit.index, dtype="Int64")
    audit.loc[included, "FINAL_DOMAIN_RANK"] = groups.cumcount() + 1
    audit.loc[included, "FINAL_DOMAIN_SIZE"] = groups.SNP.transform("size")
    panel = audit.loc[included].sort_values(
        ["PRIMARY_DOMAIN", "FINAL_DOMAIN_RANK", "SNP"], kind="mergesort"
    ).reset_index(drop=True).copy()
    _check_invariants(frame, panel, audit)
    return panel, audit


def _display_path(path: Path) -> str:
    return os.path.relpath(path.resolve(), config.REPO_ROOT)


def _report(
    input_path: Path, input_sha256: str, panel: pd.DataFrame, audit: pd.DataFrame,
    output_path: Path, audit_path: Path, report_path: Path, manifest_path: Path, manifest: dict,
) -> str:
    counts = _counts(audit)
    r2_threshold, window_kb = manifest["r2_threshold"], manifest["window_kb"]
    lines = [
        "Step 09: final candidate-panel assembly and QC after domain-specific LD clumping",
        f"Input file: {_display_path(input_path)}",
        f"Input SHA256: {input_sha256}",
        f"Total Step 08 SNPs: {counts['total']}",
        f"Included SNPs: {counts['included']}",
        f"LD-redundant excluded SNPs: {counts['excluded_ld_redundant']}",
        f"Missing-reference unresolved SNPs: {counts['unresolved_missing_reference']}",
        f"Ambiguous-reference unresolved SNPs: {counts['unresolved_ambiguous_reference']}",
        f"Unevaluable-reference unresolved SNPs: {counts['unresolved_unevaluable_reference']}",
        f"Total unresolved SNPs: {counts['unresolved']}",
        f"Output panel size: {len(panel)}",
        f"Audit rows: {len(audit)}",
        "Row-count invariants: passed (audit = input; included + LD excluded + unresolved = input)",
        f"Panel output: {_display_path(output_path)}",
        f"Audit output: {_display_path(audit_path)}",
        f"Report output: {_display_path(report_path)}",
        "Inclusion policy: " + INCLUSION_POLICY,
        "No additional per-domain quota, score, percentile or GWAS p-value cutoff is applied.",
        "Original evidence and Step 07/08 ranking fields are unchanged.",
        "FINAL_DOMAIN_RANK is a sequential post-LD position (1..N), even for tied biological scores;",
        "FINAL_DOMAIN_SIZE counts included SNPs only. Both fields are blank for excluded/unresolved rows.",
        "Audit ordering: PRIMARY_DOMAIN asc, DOMAIN_RANK asc, DOMAIN_PERCENTILE desc,",
        "SNP_PRIORITY_SCORE desc, GWAS_P_VALUE asc, SNP asc; optional keys skipped if absent, missing last.",
        "Panel ordering: PRIMARY_DOMAIN asc, FINAL_DOMAIN_RANK asc, SNP asc.",
        f"LD consistency checks: r2 >= {r2_threshold:g}, distance <= {window_kb:g} kb",
        f"Verified Step 08 manifest: {_display_path(manifest_path)}",
        f"LD reference build declared: {manifest['reference_build_declared']}",
        f"LD reference build evidence: {manifest['reference_build_evidence']}",
        f"LD reference samples: {len(manifest['ld_sample_ids'])} pedigree founders",
        *(f"LD reference {suffix} SHA256: {record['sha256']} ({record['target']})"
          for suffix, record in sorted(manifest["reference_files"].items())),
        PRS_NOTE,
        "This candidate panel is not a finished PRS. "
        "No effect alleles, betas or genotype weights are inferred.",
        "LD was resolved within primary domains only; cross-domain independence is not established.",
        "Reference ancestry/provenance and input genome-build compatibility inherit Step 08 limitations.",
        "Unresolved SNPs need additional reference/coordinate/allele or evaluable genotype evidence;",
        "downstream PRS development requires effect-allele and effect-size harmonization "
        "from appropriate GWAS.",
        "",
        "PRIMARY_DOMAIN\tinput\tincluded\texcluded_ld_redundant\tunresolved_missing_reference"
        "\tunresolved_ambiguous_reference\tunresolved_unevaluable_reference\tunresolved",
    ]
    for domain, group in audit.groupby("PRIMARY_DOMAIN", sort=True):
        domain_counts = _counts(group)
        keys = ["total", *STATUS_MAP.values(), "unresolved"]
        lines.append("\t".join([domain, *(str(domain_counts[key]) for key in keys)]))
    return "\n".join(lines) + "\n"


def _read_ld_manifest(path: Path, input_sha256: str) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Missing Step 08 manifest: {path}. Rerun Step 08 to establish provenance.")
    try:
        manifest = json.loads(path.read_bytes())
        if manifest["schema_version"] != 1:
            raise ValueError("unsupported schema version")
        if manifest["output_sha256"] != input_sha256:
            raise ValueError("output SHA256 does not match the Step 08 input table")
        if not re.fullmatch(r"[a-f0-9]{64}", manifest["input_sha256"]):
            raise ValueError("missing or invalid Step 07 input SHA256")
        validate_ld_parameters(manifest["r2_threshold"], manifest["window_kb"])
        for key in ("reference_build_declared", "reference_build_evidence"):
            if not isinstance(manifest[key], str) or not manifest[key]:
                raise ValueError(f"invalid {key}")
        files = manifest["reference_files"]
        if set(files) != {".pgen", ".pvar", ".psam"} or any(
            not re.fullmatch(r"[a-f0-9]{64}", row["sha256"])
            or not isinstance(row["target"], str) or not row["target"]
            or not isinstance(row["size"], int) or row["size"] <= 0
            for row in files.values()
        ):
            raise ValueError("invalid reference fingerprints")
        ids = manifest["ld_sample_ids"]
        if not isinstance(ids, list) or not ids or any(
            not isinstance(sample, list) or len(sample) != 2
            or any(not isinstance(value, str) or not value.strip() for value in sample)
            for sample in ids
        ) or len({tuple(sample) for sample in ids}) != len(ids):
            raise ValueError("invalid LD sample list")
    except (TypeError, ValueError, KeyError, AttributeError) as exc:
        raise ValueError(f"Invalid Step 08 manifest {path}: {exc}") from exc
    return manifest


def run_final_candidate_panel(
    input_path: Path | None = None,
    output_path: Path | None = None,
    audit_path: Path | None = None,
    report_path: Path | None = None,
    manifest_path: Path | None = None,
) -> pd.DataFrame:
    """Read Step 08 as text, validate, then write the panel, audit and deterministic QC."""
    input_path = Path(input_path if input_path is not None else config.STEP8_OUTPUT)
    output_path = Path(output_path if output_path is not None else config.STEP9_OUTPUT)
    audit_path = Path(audit_path if audit_path is not None else config.STEP9_AUDIT)
    report_path = Path(report_path if report_path is not None else config.STEP9_REPORT)
    manifest_path = Path(manifest_path) if manifest_path is not None else ld_manifest_path(input_path)
    paths = [input_path, output_path, audit_path, report_path, manifest_path]
    if len({path.resolve() for path in paths}) != len(paths):
        raise ValueError("Step 09 input, panel, audit and report paths must be distinct")
    if not input_path.is_file():
        raise FileNotFoundError(f"Missing Step 08 input: {input_path}. Run Step 08 first.")
    input_bytes = input_path.read_bytes()
    # Parse and hash the same snapshot, so provenance always describes the input
    # actually classified, even if another process replaces the file meanwhile.
    source_text = input_bytes.decode("utf-8-sig")
    columns = next(csv.reader(io.StringIO(source_text), delimiter="\t"), [])
    if len(columns) != len(set(columns)):
        raise ValueError("Step 08 column names must be unique")
    # Preserve even tiny p-values, blank cells and literal NA annotations.
    source = pd.read_csv(io.StringIO(source_text), sep="\t", dtype=str, keep_default_na=False)
    input_sha256 = hashlib.sha256(input_bytes).hexdigest()
    manifest = _read_ld_manifest(manifest_path, input_sha256)
    panel, audit = build_final_candidate_panel(
        source, r2_threshold=manifest["r2_threshold"], window_kb=manifest["window_kb"],
    )
    report = _report(input_path, input_sha256, panel, audit, output_path, audit_path, report_path,
                     manifest_path, manifest)
    for path in (output_path, audit_path, report_path):
        ensure_parent_dir(path)
    panel.to_csv(output_path, sep="\t", index=False, na_rep="")
    audit.to_csv(audit_path, sep="\t", index=False, na_rep="")
    report_path.write_text(report)
    logger.info("Step 09 counts: %s", _counts(audit))
    logger.info("Wrote %d panel rows to %s, %d audit rows to %s and QC to %s",
                len(panel), output_path, len(audit), audit_path, report_path)
    return panel


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=config.STEP8_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP9_OUTPUT)
    parser.add_argument("--audit", type=Path, default=config.STEP9_AUDIT)
    parser.add_argument("--report", type=Path, default=config.STEP9_REPORT)
    parser.add_argument("--manifest", type=Path, help="Step 08 manifest (default: alongside its table)")
    args = parser.parse_args()
    try:
        run_final_candidate_panel(args.input, args.output, args.audit, args.report, args.manifest)
    except (ValueError, RuntimeError, OSError) as exc:
        parser.exit(1, f"Step 09 error: {exc}\n")


if __name__ == "__main__":
    main()
