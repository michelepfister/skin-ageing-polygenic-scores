"""Step 08: domain-specific LD clumping, preserving all Step 07 evidence.

PLINK supplies unphased dosage-correlation r²; Python greedily selects SNPs
using biological rank. No biological annotation is converted to a p-value.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.snp_priority_score import validate_snps
from pipeline.utils import ensure_parent_dir, file_identity, get_logger, read_snp_table, sha256_file

logger = get_logger(__name__)
LD_COLUMNS = ["LD_REFERENCE_MATCH", "LD_STATUS", "LD_INDEX_SNP", "LD_R2", "LD_DISTANCE_BP"]


@contextmanager
def _plink_workspace(intermediate: Path):
    """Clean successful scratch runs, but retain failed-run diagnostics."""
    workdir = Path(tempfile.mkdtemp(prefix="run_", dir=intermediate))
    try:
        yield workdir
    except Exception as exc:
        (workdir / "failure.txt").write_text(str(exc) + "\n")
        logger.error("Step 08 failed; diagnostics retained in %s", workdir)
        raise
    else:
        shutil.rmtree(workdir)


@dataclass(frozen=True)
class ReferenceVariant:
    chrom: str
    position: int
    ref: str
    alt: str


def validate_ld_parameters(r2_threshold: float, window_kb: float) -> None:
    if not math.isfinite(r2_threshold) or not 0 <= r2_threshold <= 1:
        raise ValueError("LD r² threshold must be finite and in [0, 1]")
    if not math.isfinite(window_kb) or window_kb <= 0:
        raise ValueError("LD window (kb) must be finite and positive")


def validate_input(frame: pd.DataFrame) -> pd.DataFrame:
    """Validate and order by Step 07 priority without changing original values."""
    if not frame.columns.is_unique:
        raise ValueError("Step 07 column names must be unique")
    validate_snps(frame)
    for col in ("PRIMARY_DOMAIN", "DOMAIN_RANK"):
        if col not in frame:
            raise ValueError(f"Missing required Step 07 column: {col}")
    if set(LD_COLUMNS).intersection(frame.columns):
        raise ValueError("Expected Step 07 input without existing LD metadata columns")
    keys = frame.copy().reset_index(drop=True)
    for col in ("SNP", "PRIMARY_DOMAIN"):
        values = keys[col]
        if values.isna().any() or not values.map(lambda x: isinstance(x, str)).all():
            raise ValueError(f"{col} must contain nonempty string identifiers")
        if values.str.strip().eq("").any() or values.ne(values.str.strip()).any():
            raise ValueError(f"{col} must be nonempty, without leading/trailing whitespace")
    if keys.SNP.str.contains(r"\s").any():
        raise ValueError("SNP identifiers must not contain whitespace")
    columns, ascending = ["PRIMARY_DOMAIN", "DOMAIN_RANK"], [True, True]
    for col in ("DOMAIN_RANK", "DOMAIN_PERCENTILE", "SNP_PRIORITY_SCORE", "GWAS_P_VALUE"):
        if col not in keys:
            continue
        if col == "GWAS_P_VALUE":
            # GWAS p-values may be smaller than binary64 can represent. Decimal
            # preserves the requested ordering instead of silently tying at zero.
            def pvalue_key(value):
                if pd.isna(value) or value == "":
                    return None
                try:
                    number = Decimal(str(value))
                except InvalidOperation as exc:
                    raise ValueError("Step 07 GWAS_P_VALUE must be numeric or missing") from exc
                if not number.is_finite() or not 0 <= number <= 1:
                    raise ValueError("Step 07 GWAS_P_VALUE must be finite and in [0, 1] or missing")
                return number
            keys[col] = keys[col].map(pvalue_key)
            columns.append(col)
            ascending.append(True)
            continue
        # Empty TSV cells are missing, but nonempty malformed values are errors.
        try:
            numeric = pd.to_numeric(keys[col].replace("", None), errors="raise")
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Step 07 {col} must be numeric or missing") from exc
        if numeric.isin([float("inf"), -float("inf")]).any():
            raise ValueError(f"Step 07 {col} must be finite or missing")
        if col == "DOMAIN_RANK":
            if numeric.isna().any() or (numeric < 1).any() or (numeric % 1 != 0).any():
                raise ValueError("DOMAIN_RANK must contain positive integers for every SNP")
        elif col in ("DOMAIN_PERCENTILE", "GWAS_P_VALUE") and not numeric.dropna().between(0, 1).all():
            raise ValueError(f"Step 07 {col} must be in [0, 1] or missing")
        keys[col] = numeric
        if col != "DOMAIN_RANK":
            columns.append(col)
            ascending.append(col == "GWAS_P_VALUE")
    columns.append("SNP")
    ascending.append(True)
    order = keys.sort_values(columns, ascending=ascending, na_position="last", kind="mergesort").index
    return frame.iloc[order].copy().reset_index(drop=True)


def validate_reference_files(prefix: Path) -> dict[str, int | list[tuple[str, str]]]:
    """Check file presence and PSAM structure; PLINK checks genotype readability."""
    for suffix in (".pgen", ".pvar", ".psam"):
        path = Path(f"{prefix}{suffix}")
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(
                f"Missing or empty LD reference panel file: {path}. "
                "Run 'European GRCh38 reference panel/prepare_1000G_EUR.sh' "
                "or set GWAS_PIPELINE_LD_REFERENCE_PREFIX."
            )
    with Path(f"{prefix}.psam").open() as handle:
        header = handle.readline().lstrip("#").split()
        if "IID" not in header or len(header) != len(set(header)):
            raise ValueError("Malformed reference PSAM: expected a unique IID column in the header")
        if ("PAT" in header) != ("MAT" in header):
            raise ValueError("Malformed reference PSAM: PAT and MAT must be provided together")
        samples = set()
        founders = []
        for line_number, line in enumerate(handle, 2):
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError(f"Malformed reference PSAM at line {line_number}")
            row = dict(zip(header, fields))
            sample = (row.get("FID", "0"), row["IID"])
            if row["IID"] in ("0", ".") or sample in samples:
                raise ValueError(f"Malformed reference PSAM: invalid/duplicate sample at line {line_number}")
            samples.add(sample)
            if row.get("PAT", "0") == row.get("MAT", "0") == "0":
                founders.append(sample)
    if not samples:
        raise ValueError("Malformed reference PSAM: no samples")
    return {"samples": len(samples), "pedigree_founders": len(founders), "founder_ids": founders}


def read_reference_variants(
    prefix: Path, snps: set[str]
) -> tuple[dict[str, ReferenceVariant], dict[str, object]]:
    """Stream the full PVAR once; separate unique matches from ambiguous IDs.

    Duplicate unrelated reference IDs (including '.') cannot affect extraction;
    duplicate candidates remain unresolved even when their alleles agree.
    """
    variants: dict[str, ReferenceVariant] = {}
    ambiguous: dict[str, list[ReferenceVariant]] = {}
    header = None
    references = []
    contigs = {}
    count = 0
    with Path(f"{prefix}.pvar").open() as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("##"):
                if line.startswith("##reference="):
                    references.append(line.strip().partition("=")[2])
                match = re.match(r"##contig=<ID=(?:chr)?(\d+),length=(\d+)", line)
                if match:
                    contigs[match[1]] = int(match[2])
                continue
            if line.startswith("#CHROM"):
                if header is not None:
                    raise ValueError("Malformed reference PVAR: repeated header")
                header = line.rstrip("\r\n").split("\t")
                if header[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"] or len(set(header)) != len(header):
                    raise ValueError("Malformed reference PVAR: expected #CHROM POS ID REF ALT columns")
                continue
            if header is None:
                raise ValueError("Malformed reference PVAR: missing #CHROM header")
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"Malformed reference PVAR: wrong column count at line {line_number}")
            chrom, pos, snp, ref, alt = fields[:5]
            if not pos.isdecimal() or int(pos) <= 0 or not all((chrom, snp, ref, alt)):
                raise ValueError(f"Malformed reference PVAR: invalid variant at line {line_number}")
            count += 1
            if snp in snps:
                if ref == "." or alt == ".":
                    raise ValueError(f"Malformed reference PVAR: missing alleles for {snp}")
                variant = ReferenceVariant(chrom.removeprefix("chr"), int(pos), ref, alt)
                if snp in ambiguous:
                    ambiguous[snp].append(variant)
                elif snp in variants:
                    ambiguous[snp] = [variants.pop(snp), variant]
                else:
                    variants[snp] = variant
    if header is None or not count:
        raise ValueError("Malformed reference PVAR: no variant records/header")
    # Reference metadata can establish its own build, but not the GWAS input build.
    description = " ".join(references)
    if re.search(r"GRCh37|hg19", description, re.I):
        raise ValueError("Reference build mismatch: GRCh37/hg19 metadata, expected GRCh38/hg38")
    expected_lengths = {"1": 248956422, "2": 242193529}
    for chrom, length in expected_lengths.items():
        if chrom in contigs and contigs[chrom] != length:
            raise ValueError(f"Reference build mismatch: chromosome {chrom} length is not GRCh38")
    verified = bool(re.search(r"GRCh38|hg38", description, re.I)) or all(
        contigs.get(chrom) == length for chrom, length in expected_lengths.items()
    )
    return variants, {
        "variant_records": count,
        "ambiguous_candidates": {
            snp: [asdict(variant) for variant in records]
            for snp, records in sorted(ambiguous.items())
        },
        "build_evidence": "PVAR reference/contig metadata supports GRCh38" if verified else
        "GRCh38 configured; not independently established from PVAR metadata",
    }


def _pair_key(a: str, b: str) -> tuple[str, str]:
    return tuple(sorted((a, b)))


def _eligible(a: ReferenceVariant, b: ReferenceVariant, window_kb: float) -> bool:
    return a.chrom == b.chrom and abs(a.position - b.position) <= window_kb * 1000


def select_domain_snps(
    frame: pd.DataFrame,
    reference: dict[str, ReferenceVariant],
    pairs: dict[tuple[str, str], float],
    r2_threshold: float = config.LD_R2_THRESHOLD,
    window_kb: float = config.LD_WINDOW_KB,
    ambiguous_snps: set[str] | None = None,
    unevaluable_snps: set[str] | None = None,
) -> pd.DataFrame:
    """Greedy selection from a validated LD graph; absent edges mean no redundancy.

    The PLINK reader checks completeness of all eligible same-domain pairs before
    calling this function. A clumped SNP never becomes an index for another SNP.
    """
    validate_ld_parameters(r2_threshold, window_kb)
    ambiguous_snps = ambiguous_snps or set()
    if ambiguous_snps.intersection(reference):
        raise ValueError("Ambiguous SNPs must not enter the unique reference matches")
    unevaluable_snps = unevaluable_snps or set()
    if not unevaluable_snps.issubset(reference):
        raise ValueError("Unevaluable SNPs must have a unique reference match")
    result = validate_input(frame)
    edges = {}
    for (a, b), r2 in pairs.items():
        if a == b or a not in reference or b not in reference or not math.isfinite(r2) or not 0 <= r2 <= 1:
            raise ValueError(f"Invalid LD pair: {a}, {b}, r²={r2}")
        key = _pair_key(a, b)
        if key in edges and edges[key] != r2:
            raise ValueError(f"Conflicting duplicate LD pair: {a}, {b}")
        edges[key] = r2
    result["LD_REFERENCE_MATCH"] = result.SNP.isin(reference)
    result["LD_STATUS"] = "missing_reference"
    result.loc[result.SNP.isin(ambiguous_snps), "LD_STATUS"] = "ambiguous_reference"
    result.loc[result.SNP.isin(unevaluable_snps), "LD_STATUS"] = "unevaluable_reference"
    result["LD_INDEX_SNP"] = pd.Series(pd.NA, index=result.index, dtype="string")
    result["LD_R2"] = float("nan")
    result["LD_DISTANCE_BP"] = pd.Series(pd.NA, index=result.index, dtype="Int64")
    for _, domain in result.groupby("PRIMARY_DOMAIN", sort=True):
        retained = []
        for row in domain.itertuples():
            snp = row.SNP
            if snp not in reference or snp in unevaluable_snps:
                continue
            for index_snp in retained:
                r2 = edges.get(_pair_key(snp, index_snp))
                if r2 is not None and r2 >= r2_threshold and _eligible(
                    reference[snp], reference[index_snp], window_kb
                ):
                    result.loc[row.Index, "LD_STATUS"] = "clumped"
                    result.loc[row.Index, "LD_INDEX_SNP"] = index_snp
                    result.loc[row.Index, "LD_R2"] = r2
                    result.loc[row.Index, "LD_DISTANCE_BP"] = abs(
                        reference[snp].position - reference[index_snp].position
                    )
                    break
            else:
                retained.append(snp)
                result.loc[row.Index, "LD_STATUS"] = "retained"
                result.loc[row.Index, "LD_INDEX_SNP"] = snp
    return result


def _run_plink(command: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, cwd=cwd, check=True, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise RuntimeError(
            f"PLINK 2 executable not found: {command[0]}. Install plink2 on PATH or set PLINK2."
        ) from exc
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(
            f"PLINK 2 failed; check reference files and supported flags.\n{exc.stdout}\n{exc.stderr}"
        ) from exc
    except OSError as exc:
        raise RuntimeError(f"Cannot execute PLINK 2 ({command[0]}): {exc}") from exc


def check_plink(plink: str) -> tuple[str, str]:
    executable = shutil.which(plink)
    if executable is None:
        raise RuntimeError(f"PLINK 2 executable not found: {plink}. Install plink2 on PATH or set PLINK2.")
    version = _run_plink([executable, "--version"]).stdout.strip()
    if not version.startswith("PLINK v2"):
        raise RuntimeError(f"Expected PLINK 2, detected: {version}")
    help_text = _run_plink([executable, "--help", "r2-unphased", "ld-window", "ld-window-kb",
                            "ld-window-r2", "write-snplist", "freq"]).stdout
    for flag in ("--r2-unphased", "--ld-window-kb", "--ld-window-r2", "--write-snplist", "--freq"):
        if flag not in help_text:
            raise RuntimeError(f"Installed PLINK 2 help does not support required {flag}; update PLINK 2.")
    return executable, version


def _expected_pairs(frame: pd.DataFrame, reference: dict, window_kb: float) -> set[tuple[str, str]]:
    expected = set()
    for _, domain in frame.groupby("PRIMARY_DOMAIN", sort=True):
        snps = sorted(set(domain.SNP) & reference.keys())
        for i, a in enumerate(snps):
            for b in snps[i + 1:]:
                if _eligible(reference[a], reference[b], window_kb):
                    expected.add(_pair_key(a, b))
    return expected


def read_ld_pairs(path: Path, reference: dict, expected: set) -> dict[tuple[str, str], float]:
    """Read PLINK's supported tabular schema; never infer independence from a gap."""
    pairs = {}
    if not path.is_file():
        raise ValueError(f"PLINK did not produce the required LD report: {path}")
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#CHROM_A", "POS_A", "ID_A", "CHROM_B", "POS_B", "ID_B", "UNPHASED_R2"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Malformed PLINK LD report: expected columns {sorted(required)}")
        for row in reader:
            a, b = row["ID_A"], row["ID_B"]
            if a not in reference or b not in reference or a == b:
                raise ValueError(f"Malformed PLINK LD report: unexpected SNP pair {a}, {b}")
            key = _pair_key(a, b)
            for snp, suffix in ((a, "A"), (b, "B")):
                chrom_col = "#CHROM_A" if suffix == "A" else "CHROM_B"
                if (row[chrom_col].removeprefix("chr") != reference[snp].chrom
                        or int(row[f"POS_{suffix}"]) != reference[snp].position):
                    raise ValueError(f"PLINK/PVAR coordinates disagree for {snp}")
            try:
                r2 = float(row["UNPHASED_R2"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Malformed PLINK r² for {a}, {b}") from exc
            if not math.isfinite(r2) or not 0 <= r2 <= 1:
                if key in expected:
                    raise ValueError(
                        f"Undefined/invalid LD for {a}, {b}; inspect monomorphic/missing genotypes"
                    )
                continue
            if key in pairs:
                raise ValueError(f"Duplicate LD pair in PLINK report: {a}, {b}")
            pairs[key] = r2
    missing = expected - pairs.keys()
    if missing:
        raise ValueError(
            f"PLINK omitted {len(missing)} within-window same-domain LD pairs, e.g. {sorted(missing)[:3]}. "
            "LD is unevaluable (possibly monomorphic/missing genotypes); no independence is assumed."
        )
    return pairs


def read_unevaluable_variants(path: Path, reference: dict[str, ReferenceVariant]) -> dict[str, str]:
    """Identify monomorphic/no-call candidates from exact founder allele counts.

    Frequency rounding must not turn a rare polymorphic variant into an
    unresolved one. Other sources of undefined pairwise LD still cause errors.
    """
    if not path.is_file():
        raise ValueError(f"PLINK did not produce the required allele-count report: {path}")
    seen = set()
    unevaluable = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#CHROM", "ID", "REF", "ALT", "REF_CT", "ALT_CTS", "OBS_CT"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Malformed PLINK allele-count report: missing required columns")
        for row in reader:
            snp = row["ID"]
            if snp not in reference or snp in seen:
                raise ValueError(f"Malformed PLINK allele-count report: unexpected/duplicate SNP {snp}")
            seen.add(snp)
            variant = reference[snp]
            if (row["#CHROM"].removeprefix("chr"), row["REF"], row["ALT"]) != (
                variant.chrom, variant.ref, variant.alt
            ):
                raise ValueError(f"PLINK/PVAR alleles disagree for {snp}")
            try:
                total = Decimal(row["OBS_CT"])
                counts = [Decimal(row["REF_CT"])] + [Decimal(x) for x in row["ALT_CTS"].split(",")]
            except (InvalidOperation, TypeError, AttributeError) as exc:
                raise ValueError(f"Malformed PLINK allele counts for {snp}") from exc
            if (len(counts) != len(variant.alt.split(",")) + 1
                    or not total.is_finite() or total < 0
                    or any(not value.is_finite() or value < 0 for value in counts)
                    or sum(counts) != total):
                raise ValueError(f"Malformed PLINK allele counts for {snp}")
            if total == 0:
                unevaluable[snp] = "no_observed_founder_alleles"
            elif max(counts) == total:
                unevaluable[snp] = "monomorphic_in_founders"
    if seen != set(reference):
        raise ValueError("PLINK allele-count candidate set disagrees with PVAR matches")
    return dict(sorted(unevaluable.items()))


def _counts(frame: pd.DataFrame) -> dict[str, int]:
    return {
        "input": len(frame), "matched": int(frame.LD_REFERENCE_MATCH.sum()),
        "missing": int(frame.LD_STATUS.eq("missing_reference").sum()),
        "ambiguous": int(frame.LD_STATUS.eq("ambiguous_reference").sum()),
        "unevaluable": int(frame.LD_STATUS.eq("unevaluable_reference").sum()),
        "retained": int(frame.LD_STATUS.eq("retained").sum()),
        "clumped": int(frame.LD_STATUS.eq("clumped").sum()),
    }


def _display_path(path: Path) -> str:
    return os.path.relpath(path.resolve(), config.REPO_ROOT)


def ld_manifest_path(table_path: Path) -> Path:
    """Locate the provenance file that travels with a Step 8 table."""
    return table_path.with_suffix(".manifest.json")


def _fingerprint_reference(prefix: Path) -> tuple[dict, dict]:
    fingerprints, identities = {}, {}
    for suffix in (".pgen", ".pvar", ".psam"):
        path = Path(f"{prefix}{suffix}")
        target = path.resolve(strict=True)
        with target.open("rb") as handle:
            identity = file_identity(os.fstat(handle.fileno()))
            sha256 = sha256_file(handle)
            if file_identity(os.fstat(handle.fileno())) != identity:
                raise RuntimeError(f"LD reference changed while hashing: {path}")
        fingerprints[suffix] = {"target": _display_path(target), "sha256": sha256, "size": identity[2]}
        identities[path] = (target, identity)
    return fingerprints, identities


def _check_reference_identity(identities: dict) -> None:
    for path, (target, identity) in identities.items():
        if path.resolve(strict=True) != target or file_identity(path.stat()) != identity:
            raise RuntimeError(f"LD reference changed during Step 08: {path}")


def run_ld_clumping(
    input_path: Path | None = None,
    output_path: Path | None = None,
    report_path: Path | None = None,
    reference_prefix: Path | None = None,
    plink: str | None = None,
    r2_threshold: float | None = None,
    window_kb: float | None = None,
    intermediate_dir: Path | None = None,
) -> pd.DataFrame:
    """Run Step 08 and write the full audit table, deterministic QC and LD evidence."""
    input_path = Path(input_path if input_path is not None else config.STEP7_OUTPUT)
    output_path = Path(output_path if output_path is not None else config.STEP8_OUTPUT)
    report_path = Path(report_path if report_path is not None else config.STEP8_REPORT)
    prefix = Path(reference_prefix if reference_prefix is not None else config.LD_REFERENCE_PREFIX)
    intermediate = Path(intermediate_dir if intermediate_dir is not None else config.LD_INTERMEDIATE_DIR)
    threshold = config.LD_R2_THRESHOLD if r2_threshold is None else r2_threshold
    window = config.LD_WINDOW_KB if window_kb is None else window_kb
    validate_ld_parameters(threshold, window)
    paths = [input_path, output_path, report_path, ld_manifest_path(output_path),
             *(Path(f"{prefix}{suffix}") for suffix in (".pgen", ".pvar", ".psam"))]
    if len({path.resolve() for path in paths}) != len(paths):
        raise ValueError("Step 08 input, outputs and reference files must have distinct paths")
    executable, version = check_plink(plink or config.PLINK2_EXECUTABLE)
    if not input_path.is_file():
        raise FileNotFoundError(f"Missing Step 07 input: {input_path}. Run Step 07 first.")
    input_bytes = input_path.read_bytes()
    source = io.StringIO(input_bytes.decode("utf-8-sig"))
    columns = next(csv.reader(source, delimiter="\t"), [])
    source.seek(0)
    if len(columns) != len(set(columns)):
        raise ValueError("Step 07 column names must be unique")
    # Strings preserve every original TSV field verbatim; numeric sort keys are
    # separate. This avoids loss of tiny GWAS p-values or changes to annotations.
    frame = validate_input(read_snp_table(source))
    sample_info = validate_reference_files(prefix)
    fingerprints, identities = _fingerprint_reference(prefix)
    _check_reference_identity(identities)
    sample_info = validate_reference_files(prefix)
    if not sample_info["founder_ids"]:
        raise ValueError("LD reference contains no pedigree founders")
    logger.info("Scanning reference PVAR for %d Step 07 SNPs", len(frame))
    reference, reference_info = read_reference_variants(prefix, set(frame.SNP))
    ambiguous = reference_info["ambiguous_candidates"]
    percent = 100 * len(reference) / len(frame) if len(frame) else 0.0
    logger.info("Reference match: %d/%d (%.2f%%); missing: %d; ambiguous: %d",
                len(reference), len(frame), percent, len(frame) - len(reference) - len(ambiguous),
                len(ambiguous))
    if ambiguous:
        logger.warning("Duplicate reference IDs remain unresolved and are excluded from LD: %s",
                       ", ".join(ambiguous))
    expected = _expected_pairs(frame, reference, window)
    intermediate.mkdir(parents=True, exist_ok=True)
    # A fresh run directory prevents stale .vcor files from influencing a rerun.
    # Publish only after validation. Fixed relative filenames keep the manifest
    # deterministic, while the PLINK log retains its runtime diagnostics.
    with _plink_workspace(intermediate) as workdir:
        (workdir / "candidates.txt").write_text("".join(f"{snp}\n" for snp in sorted(reference)))
        (workdir / "founders.keep").write_text(
            "#FID\tIID\n" + "".join(f"{fid}\t{iid}\n" for fid, iid in sample_info["founder_ids"])
        )
        command = [executable, "--pfile", str(prefix.resolve()), "--extract", "candidates.txt",
                   "--keep", "founders.keep",
                   "--allow-extra-chr", "--threads", "1", "--freq", "counts",
                   "cols=chrom,ref,alt,reffreq,altfreq,nobs", "--ac-founders",
                   "--write-snplist", "--out", "ld"]
        pairs = {}
        unevaluable = {}
        if expected:
            command += ["--r2-unphased", "cols=chrom,pos,id,maj,nonmaj",
                        "--ld-window", str(len(reference) + 1),
                        "--ld-window-kb", str(window), "--ld-window-r2", "0"]
        if reference:
            completed = _run_plink(command, cwd=workdir)
            (workdir / "plink.stdout.txt").write_text(completed.stdout + completed.stderr)
            snplist = workdir / "ld.snplist"
            if not snplist.is_file():
                raise ValueError("PLINK did not produce the candidate .snplist")
            observed = snplist.read_text().splitlines()
            if len(observed) != len(set(observed)) or set(observed) != set(reference):
                raise ValueError(
                    "PLINK candidate set disagrees with PVAR matches; no variants may silently disappear"
                )
            unevaluable = read_unevaluable_variants(workdir / "ld.acount", reference)
            evaluable = {snp: variant for snp, variant in reference.items() if snp not in unevaluable}
            expected = _expected_pairs(frame, evaluable, window)
            if unevaluable:
                logger.warning("Reference candidates with unevaluable founder LD: %s", unevaluable)
            if expected:
                pairs = read_ld_pairs(workdir / "ld.vcor", reference, expected)
        _check_reference_identity(identities)
        result = select_domain_snps(frame, reference, pairs, threshold, window,
                                    set(ambiguous), set(unevaluable))
        manifest_command = command.copy() if reference else []
        if manifest_command:
            manifest_command[0] = plink or config.PLINK2_EXECUTABLE
            manifest_command[2] = _display_path(prefix)
        output_bytes = result.to_csv(sep="\t", index=False, na_rep="").encode("utf-8")
        manifest = {
            "schema_version": 1, "output_sha256": hashlib.sha256(output_bytes).hexdigest(),
            "reference_files": fingerprints,
            "reference_build_declared": config.LD_REFERENCE_BUILD,
            "reference_build_evidence": reference_info["build_evidence"],
            "gwas_build_compatibility": "not established; match by exact SNP ID",
            "ld_sample_ids": sample_info["founder_ids"],
            "ld_statistic": "PLINK --r2-unphased",

            "plink_version": version, "command": manifest_command,
            "command_path_note": (
                "--pfile is relative to project root; remaining paths are relative to this folder"
            ),
            "input_sha256": hashlib.sha256(input_bytes).hexdigest(),
            "reference_prefix": _display_path(prefix),
            "ambiguous_reference_candidates": ambiguous,
            "unevaluable_reference_candidates": unevaluable,
            "duplicate_reference_policy": (
                "Exclude all records for duplicate candidate IDs; preserve unresolved rows"
            ),
            "r2_threshold": threshold, "window_kb": window, "expected_same_domain_pairs": len(expected),
        }
        manifest_text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        (workdir / "command.json").write_text(manifest_text)
        # Remove only this module's known artifacts from previous successful runs.
        artifacts = [
            "founders.keep", "candidates.txt", "command.json", "ld.log", "ld.acount",
            "ld.afreq", "ld.snplist", "ld.vcor", "plink.stdout.txt",
        ]
        for name in artifacts:
            target = intermediate / name
            source = workdir / name
            if source.exists():
                shutil.copyfile(source, target)
            elif target.is_file():
                target.unlink()
    counts = _counts(result)
    lines = [
        "Step 08: domain-specific biology-aware LD clumping",
        f"PLINK version: {version}", f"Reference panel: {_display_path(prefix)}",
        f"Reference genome build: {config.LD_REFERENCE_BUILD}",
        f"Reference build evidence: {reference_info['build_evidence']}",
        "Input build compatibility: not established.",
        "GWAS annotations may contain coordinates and alleles.",
        "GTEx GRCh38 rsID annotations do not establish the build of every GWAS input. "
        "Matching is by exact SNP ID.",
        f"Reference samples: {sample_info['samples']}; pedigree founders: {sample_info['pedigree_founders']}",
        "LD sample policy: explicit pedigree founder list; "
        "pedigree founders are not guaranteed mutually unrelated.",
        f"Reference variant records: {reference_info['variant_records']}",
        "LD statistic: squared correlation of unphased genotype/dosage vectors (PLINK --r2-unphased)",
        f"LD r2 threshold: {threshold:g} (inclusive)",
        f"LD window kb: {window:g} (inclusive, same chromosome)",
        f"Total input SNPs: {counts['input']}", f"Reference-matched SNPs: {counts['matched']}",
        f"Reference-missing SNPs: {counts['missing']}", f"Percentage matched: {percent:.2f}%",
        f"Reference-ambiguous SNPs: {counts['ambiguous']}",
        "Ambiguous reference IDs: " + (", ".join(ambiguous) or "none"),
        "Duplicate reference policy: all records for duplicate candidate IDs are excluded from LD;",
        "input rows remain ambiguous_reference, with allele records in command.json.",
        f"Reference LD-unevaluable SNPs: {counts['unevaluable']}",
        "LD-unevaluable reference IDs: " + (", ".join(unevaluable) or "none"),
        "Founder allele counts identify monomorphic/no-call variants as unevaluable_reference;",
        "these remain unresolved and do not enter greedy selection.",
        f"Retained SNPs: {counts['retained']}", f"Clumped SNPs: {counts['clumped']}",
        f"Audited within-window same-domain LD pairs: {len(expected)}",
        "Missing/ambiguous/unevaluable-reference SNPs remain unresolved for Step 09; "
        "no final panel is produced.",
        "Ordering: PRIMARY_DOMAIN asc, DOMAIN_RANK asc, DOMAIN_PERCENTILE desc, SNP_PRIORITY_SCORE desc,",
        "GWAS_P_VALUE asc, SNP asc; absent optional keys skipped, missing values last.",
        f"Provenance: {_display_path(intermediate)} "
        "(candidate IDs, PLINK log/LD/frequency reports, command manifest)",
        f"Step 07 SHA256: {manifest['input_sha256']}", "",
        "PRIMARY_DOMAIN\tinput\tmatched\tmissing\tambiguous\tunevaluable\tretained\tclumped",
    ]
    logger.info("Overall LD counts: %s", counts)
    for domain, group in result.groupby("PRIMARY_DOMAIN", sort=True):
        domain_counts = _counts(group)
        logger.info("%s: %s", domain, domain_counts)
        count_keys = ("input", "matched", "missing", "ambiguous", "unevaluable", "retained", "clumped")
        lines.append("\t".join([domain] + [str(domain_counts[key]) for key in count_keys]))
    ensure_parent_dir(output_path)
    ensure_parent_dir(report_path)
    # Publish the table and sidecar with atomic per-file replacements. A reader
    # encountering a mixed pair during publication rejects the output hash.
    with tempfile.TemporaryDirectory(dir=output_path.parent) as staging:
        staged_table = Path(staging) / output_path.name
        staged_manifest = Path(staging) / ld_manifest_path(output_path).name
        staged_table.write_bytes(output_bytes)
        staged_manifest.write_text(manifest_text, encoding="utf-8")
        staged_table.replace(output_path)
        staged_manifest.replace(ld_manifest_path(output_path))
    report_path.write_text("\n".join(lines) + "\n")
    logger.info("Wrote %d rows to %s and QC report to %s", len(result), output_path, report_path)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=config.STEP7_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP8_OUTPUT)
    parser.add_argument("--report", type=Path, default=config.STEP8_REPORT)
    parser.add_argument("--reference-prefix", type=Path, default=config.LD_REFERENCE_PREFIX)
    parser.add_argument("--plink", default=config.PLINK2_EXECUTABLE)
    parser.add_argument("--r2-threshold", type=float, default=config.LD_R2_THRESHOLD)
    parser.add_argument("--window-kb", type=float, default=config.LD_WINDOW_KB)
    parser.add_argument("--intermediate-dir", type=Path, default=config.LD_INTERMEDIATE_DIR)
    args = parser.parse_args()
    try:
        run_ld_clumping(args.input, args.output, args.report, args.reference_prefix,
                        args.plink, args.r2_threshold, args.window_kb, args.intermediate_dir)
    except (ValueError, RuntimeError, OSError) as exc:
        parser.exit(1, f"Step 08 error: {exc}\n")


if __name__ == "__main__":
    main()
