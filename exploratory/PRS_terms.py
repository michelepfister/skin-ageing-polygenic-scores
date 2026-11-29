#!/usr/bin/env python3
"""Read-only PRS input audit; never computes scores or writes output files.

Run from any directory: python3 -B PRS/PRS_terms.py
Large molecular files receive header inspection by default: their effects are
not skin-aging weights. --full-molecular streams their complete contents;
--molecular-row-limit N instead bounds their inspection. Neither option installs
readers for unsupported formats. --show-associations prints every matched GWAS
record, retaining the source line and association identity rather than picking
one estimate. --trait restricts the GWAS coverage assessment to an exact trait.
"""

from __future__ import annotations

import argparse
import bz2
import csv
import gzip
import hashlib
import math
import os
import re
import runpy
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

RS = re.compile(r"\brs\d+\b", re.I)
DNA = re.compile(r"[ACGT]+", re.I)
MISSING = {"", "na", "nan", "none", "null", ".", "?", "nr"}
ALIASES = {
    "rsID": {"snps", "snp", "rsid", "rsids", "rs_id", "id", "snp_id_current"},
    "variant ID": {"variant_id", "name"},
    "EA": {"effect_allele", "effectallele", "ea", "a1", "tested_allele"},
    "risk allele": {"strongest_snp_risk_allele", "risk_allele"},
    "OA": {"other_allele", "otherallele", "oa", "a2", "non_effect_allele"},
    "REF": {"ref", "reference_allele"},
    "ALT": {"alt", "alternate_allele"},
    "effect": {"beta", "effect_size", "or_or_beta", "odds_ratio", "or", "log_or",
               "log_odds_ratio", "slope"},
    "dosage": {"dosage", "ds", "gt", "genotype"},
    "sample": {"sample", "sample_id", "iid", "individual_id", "subject_id"},
    "chromosome": {"chrom", "chr", "chromosome", "chr_id"},
    "position": {"pos", "position", "bp", "chr_pos", "variant_pos"},
    "build": {"build", "genome_build", "reference_build", "assembly"},
    "trait": {"disease_trait", "phenotype", "trait"},
    "study": {"study", "study_id", "study_accession", "pubmedid", "gcst"},
    "effect type": {"effect_type", "effect_size_type", "beta_type", "95_ci_text"},
    "frequency": {"risk_allele_frequency", "effect_allele_frequency", "eaf", "af",
                  "impmaf", "alt_freqs", "alt_cts", "ref_ct", "obs_ct"},
}


def norm(value):
    return re.sub(r"[^a-z0-9]+", "_", str(value).lower()).strip("_")


def present(value):
    return str(value).strip().lower() not in MISSING


def number(value):
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (TypeError, ValueError):
        return None


def allele(value):
    value = str(value).strip().upper()
    return value if DNA.fullmatch(value) else ""


def fields(columns):
    found = {key: [c for c in columns if norm(c) in names] for key, names in ALIASES.items()}
    found["rsID"] += [c for c in columns if norm(c).startswith("rs_id_dbsnp")]
    return {k: v for k, v in found.items() if v}


def first(row, mapping, key):
    return next((str(row[c]).strip() for c in mapping.get(key, []) if present(row.get(c, ""))), "")


def text_open(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="")
    if path.suffix == ".bz2":
        return bz2.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="")
    return path.open("rt", encoding="utf-8-sig", errors="replace", newline="")


@dataclass
class Source:
    path: Path
    columns: list = field(default_factory=list)
    mapping: dict = field(default_factory=dict)
    metadata: list = field(default_factory=list)
    hits: dict = field(default_factory=lambda: defaultdict(list))
    scanned: int = 0
    malformed: int = 0
    status: str = "not inspected"
    kind: str = "other"


def kind_of(path):
    name = str(path).lower()
    if "gwas-catalog" in name:
        return "GWAS Catalog"
    if "gtex_eqtl" in name or ".egenes." in name or ".eqtls." in name:
        return "molecular eQTL"
    if "/pqtl/" in name:
        return "molecular pQTL"
    if path.suffix in {".pvar", ".psam", ".pgen", ".bed", ".bim", ".fam"}:
        return "reference genotype"
    if ".vcf" in name:
        return "VCF genotype"
    if "reactome" in name:
        return "pathway annotation (headerless)"
    return "pipeline/other"


def scan_text(source, panel, molecular_limit):
    """Read header; stream relevant records, retaining only final-panel hits."""
    p = source.path
    with text_open(p) as handle:
        line = handle.readline()
        while line.startswith("##"):
            source.metadata.append(line.strip())
            line = handle.readline()
        if not line:
            source.status = "empty"
            return
        if source.kind.startswith("pathway"):
            source.columns = ["UniProt ID", "Reactome ID", "URL", "pathway", "evidence", "species"]
            source.status = "headerless annotation; no variant weights/genotypes"
            return
        delimiter = "\t" if "\t" in line else "," if "," in line else None
        source.columns = next(csv.reader([line], delimiter=delimiter)) if delimiter else line.split()
        source.columns = [c.lstrip("#").strip() for c in source.columns]
        source.mapping = fields(source.columns)
        if "OR or BETA" in source.columns and "SNPS" in source.columns:
            source.kind = "GWAS Catalog"
        if source.kind == "VCF genotype":
            source.mapping["VCF FORMAT"] = ["FORMAT"]
            source.mapping["samples"] = source.columns[9:]
        if not any(k in source.mapping for k in ("rsID", "variant ID", "sample")):
            source.status = "header only; no variant/sample identifier"
            return
        is_large_molecular = source.kind.startswith("molecular") and p.stat().st_size > 256 * 1024**2
        if is_large_molecular and molecular_limit == 0:
            source.status = "header only; panel coverage UNRESOLVED (large molecular file)"
            return
        # Sample metadata is small and must be counted even without variant IDs.
        indexes = [source.columns.index(c) for c in source.mapping.get("rsID", [])]
        variant_indexes = [source.columns.index(c) for c in source.mapping.get("variant ID", [])]
        iterator = csv.reader(handle, delimiter=delimiter) if delimiter else (line.split() for line in handle)
        for row in iterator:
            if is_large_molecular and molecular_limit is not None and source.scanned >= molecular_limit:
                source.status = f"bounded scan ({source.scanned} rows); remaining coverage UNRESOLVED"
                break
            if not row or row[0].startswith("#"):
                continue
            source.scanned += 1
            if len(row) != len(source.columns):
                source.malformed += 1
                continue
            # PVAR has 75M rows; exact singleton identifiers avoid regex work.
            matched = set()
            for idx in indexes:
                value = row[idx]
                if value in panel:
                    matched.add(value)
                elif "rs" in value.lower() and p.suffix != ".pvar":
                    matched.update(x.lower() for x in RS.findall(value) if x.lower() in panel)
            if not matched:
                for idx in variant_indexes:
                    matched.update(x.lower() for x in RS.findall(row[idx]) if x.lower() in panel)
            if matched:
                record = dict(zip(source.columns, row))
                record["_line"] = source.scanned + len(source.metadata) + 1
                record["_multi_snp"] = len(set(RS.findall(" ".join(row[i] for i in indexes)))) > 1
                for snp in matched:
                    source.hits[snp].append(record)
        else:
            source.status = "complete scan"
        if source.malformed:
            source.status += f"; {source.malformed} malformed rows excluded"


def scan_parquet(source, panel):
    try:
        import pyarrow.parquet as pq
    except ImportError:
        source.status = "UNSUPPORTED: pyarrow not installed; fields/coverage UNKNOWN"
        return
    parquet = pq.ParquetFile(source.path)
    source.columns = parquet.schema_arrow.names
    source.mapping = fields(source.columns)
    wanted = sorted(
        {c for cols in source.mapping.values() for c in cols} | {c for c in source.columns if c == "gene_id"}
    )
    if not wanted:
        source.status = "schema only; no relevant fields"
        return
    for batch in parquet.iter_batches(batch_size=65536, columns=wanted):
        for record in batch.to_pylist():
            source.scanned += 1
            record = {k: str(v) if v is not None else "" for k, v in record.items()}
            ids = RS.findall(" ".join(first(record, source.mapping, k) for k in ("rsID", "variant ID")))
            for snp in set(ids) & panel:
                source.hits[snp].append(record)
    source.status = "complete projected scan; coordinate-only IDs require build/allele mapping"


def inspect(path, panel, molecular_limit, role=None):
    source = Source(path=path, kind=role or kind_of(path))
    try:
        if not path.is_file():
            source.status = "MISSING"
        elif path.suffix == ".parquet":
            scan_parquet(source, panel)
        elif path.suffix in {".pgen", ".bed"}:
            source.status = "binary sample genotypes present; per-SNP calls NOT decoded"
        elif path.suffix in {".zst", ".bgen", ".bcf", ".bgi", ".rds", ".rda", ".xlsx", ".xls", ".zip"}:
            source.status = "UNSUPPORTED; fields/coverage UNKNOWN"
        elif path.suffix in {".json", ".log", ".md"} or path.name.endswith("_report.txt"):
            source.status = "metadata/provenance; not association or sample dosage table"
        elif path.suffix in {
            ".txt",
            ".tsv",
            ".csv",
            ".gz",
            ".bz2",
            ".vcf",
            ".pvar",
            ".psam",
            ".bim",
            ".fam",
            ".vcor",
            ".acount",
            ".afreq",
            ".keep",
            ".snplist",
        }:
            if path.suffix in {".bim", ".fam"}:
                source.status = "headerless PLINK metadata present; binary calls require reader"
            else:
                scan_text(source, panel, molecular_limit)
        else:
            source.status = "UNSUPPORTED/metadata; no absence of PRS attributes inferred"
    except (OSError, ValueError, csv.Error, EOFError, RuntimeError) as exc:
        source.status = f"INCOMPLETE/ERROR: {type(exc).__name__}: {exc}"
    return source


def association(source, snp, row):
    m = source.mapping
    risk = first(row, m, "risk allele")
    risk_alleles = set(re.findall(r"\b" + re.escape(snp) + r"-([ACGT]+)\b", risk, re.I))
    # A risk-allele field is a candidate, never a verified effect allele.
    ea = allele(first(row, m, "EA"))
    candidate = ea or (next(iter(risk_alleles)).upper() if len(risk_alleles) == 1 else "")
    effect = first(row, m, "effect")
    value = number(effect)
    effect_col = next((c for c in m.get("effect", []) if present(row.get(c, ""))), "")
    typ = norm(first(row, m, "effect type"))
    ci = row.get("95% CI (TEXT)", "")
    if norm(effect_col) in {"odds_ratio", "or"} or typ in {"or", "odds_ratio"}:
        scale = "OR" if value is not None and value > 0 else "invalid OR"
    elif norm(effect_col) in {"log_or", "log_odds_ratio"} or typ in {"log_or", "log_odds_ratio"}:
        scale = "log OR"
    elif norm(effect_col) in {"beta", "slope"} or typ in {"beta", "regression_coefficient"}:
        scale = "BETA"
    elif effect_col and source.kind == "GWAS Catalog" and re.search(r"\b(increase|decrease)\b", ci, re.I):
        scale = "BETA candidate (direction text; verify original study)"
    else:
        scale = "unresolved"
    trait = first(row, m, "trait")
    study = str(row.get("STUDY", "")).strip() or first(row, m, "study")
    molecular = source.kind.startswith("molecular")
    if molecular:
        trait = "gene expression" if "eQTL" in source.kind else "protein abundance"
        study = str(source.path)
    explicit_pair = bool(ea and value is not None and scale in {"BETA", "OR", "log OR"}
                         and trait and study and not molecular and not row.get("_multi_snp"))
    return {"snp": snp, "source": source.path, "line": row.get("_line", "?"),
            "ea": ea, "candidate_ea": candidate, "effect": effect, "numeric": value is not None,
            "scale": scale, "trait": trait, "study": study, "pubmed": row.get("PUBMEDID", ""),
            "ci": ci, "pair": explicit_pair, "multi": bool(row.get("_multi_snp")), "row": row}


def valid_genotype(row, source):
    """Validate recorded sample calls only; population counts never qualify."""
    if source.kind == "VCF genotype":
        formats = row.get("FORMAT", "").split(":")
        n_alleles = 1 + len(row.get("ALT", "").split(","))
        valid = 0
        for sample in source.columns[9:]:
            vals = dict(zip(formats, row.get(sample, "").split(":")))
            ds = vals.get("DS", "")
            # Multiallelic DS vectors need allele-specific handling, not scalar interpretation.
            if n_alleles == 2 and number(ds) is not None and 0 <= number(ds) <= 2:
                valid += 1
                continue
            gt = re.split(r"[/|]", vals.get("GT", ""))
            if len(gt) == 2 and all(x.isdigit() and int(x) < n_alleles for x in gt):
                valid += 1
        return valid
    if not first(row, source.mapping, "sample"):
        return 0
    value = first(row, source.mapping, "dosage")
    if number(value) is not None and 0 <= number(value) <= 2:
        return 1
    return int(bool(re.fullmatch(r"[01][/|][01]", value)))


def table(headers, rows):
    print(" | ".join(headers))
    print(" | ".join("---" for _ in headers))
    for row in rows:
        print(" | ".join(str(x).replace("\n", " ").replace("\t", " ").replace("|", "/") for x in row))


def configure():
    # Import only the existing path constants; no pipeline stages are executed.
    repo = Path(__file__).resolve().parent
    if not (repo / "pipeline" / "config.py").is_file():
        repo = repo.parent
    config_path = repo / "pipeline" / "config.py"
    if config_path.is_file():
        cfg = runpy.run_path(str(config_path))
    else:
        cfg = {"DATA_DIR": repo / "data", "RESULTS_DIR": repo / "results"}
    return repo, cfg


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--panel", type=Path)
    parser.add_argument("--trait", help="Exact GWAS phenotype to assess; does not merge studies/scales")
    parser.add_argument("--show-associations", action="store_true", help="Print every matched association")
    limits = parser.add_mutually_exclusive_group()
    limits.add_argument("--full-molecular", action="store_true", help="Stream complete large molecular files")
    limits.add_argument(
        "--molecular-row-limit",
        type=int,
        default=0,
        help="Large molecular rows to scan (default: header only)",
    )
    args = parser.parse_args()
    if args.molecular_row_limit < 0:
        parser.error("--molecular-row-limit must be nonnegative")
    repo, cfg = configure()
    panel_path = (
        args.panel or cfg.get("STEP9_OUTPUT", Path(cfg["RESULTS_DIR"]) / "09_final_candidate_panel.tsv")
    ).resolve()
    print("PRS INPUT AUDIT — read-only; no score computation, downloads, or output files")
    print(f"Repository: {repo}\nReference candidate panel: {panel_path}")
    print(f"Phenotype restriction: {args.trait or 'none; no target PRS phenotype specified'}")
    print("Configuration: pipeline/config.py; active overrides:")
    for key, value in sorted(os.environ.items()):
        if key.startswith("GWAS_PIPELINE_") or key == "PLINK2":
            print(f"  {key}={value}")
    if not any(k.startswith("GWAS_PIPELINE_") or k == "PLINK2" for k in os.environ):
        print("  none")
    if not panel_path.is_file():
        print(
            "\nF. Final recommendation\nNOT READY: final candidate panel missing; coverage cannot be "
            "assessed."
        )
        return 1
    panel_source = inspect(panel_path, set(), 0)
    if not panel_source.mapping.get("rsID"):
        print("\nF. Final recommendation\nNOT READY: final panel lacks a recognizable SNP identifier column.")
        return 1
    with text_open(panel_path) as handle:
        first_line = handle.readline()
        delimiter = "\t" if "\t" in first_line else ","
        handle.seek(0)
        panel_rows = list(csv.DictReader(handle, delimiter=delimiter))
    panel = set()
    domains = {}
    invalid = 0
    for row in panel_rows:
        ids = RS.findall(first(row, panel_source.mapping, "rsID"))
        if len(ids) != 1:
            invalid += 1
            continue
        panel.add(ids[0].lower())
        domains[ids[0].lower()] = row.get("PRIMARY_DOMAIN", "unknown")
    if not panel:
        print("\nF. Final recommendation\nNOT READY: no valid panel rsIDs.")
        return 1
    print(f"Panel SHA256: {hashlib.sha256(panel_path.read_bytes()).hexdigest()}")
    paths = {panel_path}
    roots = {repo / "data", repo / "results", repo / "European GRCh38 reference panel",
             Path(cfg["DATA_DIR"]), Path(cfg["RESULTS_DIR"])}
    roots.update(v for k, v in cfg.items() if isinstance(v, Path) and k.endswith("_DIR") and k != "CACHE_DIR")
    for root in sorted(roots):
        if root.is_dir():
            for p in root.rglob("*"):
                if p.is_file() and not p.name.startswith(".") and p.suffix not in {".py", ".sh", ".pyc"}:
                    paths.add(p.resolve())
        elif not root.exists():
            print(f"Missing configured directory: {root}")
    paths.update(
        v.resolve()
        for k, v in cfg.items()
        if isinstance(v, Path) and k.endswith("_FILE") and not k.endswith("CACHE_FILE")
    )
    prefix = Path(
        cfg.get("LD_REFERENCE_PREFIX", repo / "European GRCh38 reference panel/output/1000G_EUR_hg38")
    )
    paths.update(Path(str(prefix) + ext).resolve() for ext in (".pgen", ".pvar", ".psam"))
    sources = []
    limit = None if args.full_molecular else args.molecular_row_limit
    for p in sorted(paths):
        if p.suffix == ".pvar" or kind_of(p).startswith("molecular") or "gwas-catalog" in p.name:
            print(f"Inspecting: {p}", flush=True)
        # Directory overrides may use arbitrary names; assign the role before
        # reading so large-file limits also apply to those paths.
        configured_role = None
        for key, role in (("GTEX_EQTL_DIR", "molecular eQTL"), ("PQTL_DIR", "molecular pQTL")):
            directory = cfg.get(key)
            if directory and p.is_relative_to(Path(directory).resolve()):
                configured_role = role
        sources.append(inspect(p, panel, limit, configured_role))
    associations = defaultdict(list)
    all_gwas = defaultdict(list)
    reference = defaultdict(list)
    genotypes = set()
    for source in sources:
        for snp, rows in source.hits.items():
            if source.path == Path(str(prefix) + ".pvar").resolve():
                reference[snp].extend(rows)
            if source.mapping.get("dosage") or source.kind == "VCF genotype":
                if any(valid_genotype(r, source) for r in rows):
                    genotypes.add(snp)
            if source.mapping.get("effect") or source.mapping.get("risk allele"):
                for row in rows:
                    a = association(source, snp, row)
                    associations[snp].append(a)
                    if source.kind == "GWAS Catalog":
                        all_gwas[snp].append(a)
    gwas = {s: [a for a in records if not args.trait or a["trait"] == args.trait]
            for s, records in all_gwas.items()}
    usable = {s for s, aa in gwas.items() if any(a["pair"] for a in aa)}
    candidate_ea = {s for s, aa in gwas.items() if any(a["candidate_ea"] for a in aa)}
    numeric = {s for s, aa in gwas.items() if any(a["numeric"] for a in aa)}
    candidate_pairs = {s for s, aa in gwas.items() if any(a["candidate_ea"] and a["numeric"]
                       and a["trait"] and a["study"] and not a["multi"] for a in aa)}
    explicit_ea = {s for s, aa in gwas.items() if any(a["ea"] for a in aa)}
    beta_candidates = {
        s for s, aa in gwas.items() if any(a["numeric"] and a["scale"].startswith("BETA") for a in aa)
    }
    phenotype = {s for s, aa in gwas.items() if any(a["trait"] and a["study"] for a in aa)}
    reference_covered = {s for s, rows in reference.items() if len(rows) == 1}
    pgen = next((s for s in sources if s.path == Path(str(prefix) + ".pgen").resolve()), None)
    psam = next((s for s in sources if s.path == Path(str(prefix) + ".psam").resolve()), None)
    stored_genotypes = reference_covered if pgen and pgen.path.is_file() and psam and psam.scanned else set()

    print("\nA. Available data sources")
    table(
        [
            "Dataset/location",
            "Detected attributes -> exact columns",
            "Panel ID hits",
            "Inspection/interpretation",
        ],
        [
            (
                s.path,
                "; ".join(k + "=" + ",".join(v) for k, v in s.mapping.items()) or "none detected/unknown",
                len(s.hits) if s.scanned else "unknown/not scanned",
                s.status + f"; rows read={s.scanned}",
            )
            for s in sources
        ],
    )
    print(
        "REF/ALT, A1/A2 and risk alleles do not establish GWAS EA/OA. ImpMAF and ALT frequencies are not EAF."
    )
    print("GTEx beta_shape1/beta_shape2 fit a distribution; pval_beta is a P-value. Neither is a PRS BETA.")
    print(
        "GTEx slope/af and variant_id/ref/alt are molecular effect/variant metadata; ALT orientation "
        "needs verification."
    )
    print("deCODE Beta/effectAllele/otherAllele describe protein abundance, not a skin-aging phenotype.")
    print(
        "\nMatched-record validity (unique panel SNPs; molecular effects assessed only as molecular effects):"
    )
    validity_rows = []
    for source in sources:
        if not (
            source.mapping.get("effect") or source.mapping.get("risk allele") or source.mapping.get("dosage")
        ):
            continue
        aa = [association(source, snp, row) for snp, rows in source.hits.items() for row in rows]
        known = source.status.startswith("complete scan") or source.status.startswith("complete projected")
        suffix = "" if known else " confirmed; remainder unknown"
        validity_rows.append(
            [
                source.path,
                str(len({a["snp"] for a in aa if a["ea"]})) + suffix,
                str(len({a["snp"] for a in aa if a["candidate_ea"]})) + suffix,
                str(len({a["snp"] for a in aa if a["numeric"]})) + suffix,
                "molecular phenotype; not skin-aging weights"
                if source.kind.startswith("molecular")
                else source.kind,
            ]
        )
    table(["Source", "Explicit DNA EA", "DNA EA/risk candidates", "Finite effects", "Scope"], validity_rows)

    print("\nB. Essential attribute availability")
    def locations(key):
        return (
            "; ".join(str(s.path) + ": " + ",".join(s.mapping[key]) for s in sources if key in s.mapping)
            or "none detected"
        )

    table(
        ["Attribute", "Available?", "Source file and column", "Notes"],
        [
            [
                "rsID",
                "Yes",
                str(panel_path) + ": " + ",".join(panel_source.mapping["rsID"]),
                "Stable ID; allele/build identity still needs checks",
            ],
            [
                "Effect allele",
                "Partial",
                locations("EA") + "; candidates: " + locations("risk allele"),
                "Molecular EA available; Catalog risk allele is unverified for signed GWAS weight",
            ],
            [
                "BETA",
                "Partial",
                locations("effect"),
                "Catalog OR or BETA is mixed/untyped; molecular effects unsuitable as skin-aging weights",
            ],
            [
                "Individual dosage",
                "Partial" if stored_genotypes or genotypes else "Unknown/No confirmed calls",
                str(prefix) + ".pgen/.pvar/.psam; " + locations("dosage"),
                "Reference sample genotypes stored; calls not decoded. No target cohort established.",
            ],
        ],
    )
    print("Contribution and total PRS are calculated quantities, not missing input columns.")

    print("\nC. Final SNP panel coverage")
    n = len(panel)
    print(
        f"Panel rows={len(panel_rows)}; unique valid rsIDs={n}; invalid identifier rows={invalid}; "
        f"duplicate ID rows={len(panel_rows) - invalid - n}"
    )

    def count(label, covered):
        print(
            f"{label}: {len(covered)}/{n} ({100 * len(covered) / n:.1f}%); without confirmed "
            f"information={n - len(covered)}"
        )

    count("Identifiable Catalog risk/effect-allele candidates (unverified)", candidate_ea)
    count("Explicit GWAS effect alleles (not risk-label inference)", explicit_ea)
    count("Numeric GWAS estimates (any scale/phenotype)", numeric)
    count("Metadata-supported BETA candidates (not validated signed weights)", beta_candidates)
    count("Allele candidate + numeric effect + trait/study, same single-SNP association", candidate_pairs)
    count("Explicit EA + typed effect, same phenotype-specific association", usable)
    count("Associated GWAS phenotype/study", phenotype)
    count("Unique current PVAR rsID records", reference_covered)
    count("Reference genotype-backed loci (structural evidence, calls not decoded)", stored_genotypes)
    count("Confirmed nonmissing sample GT/DS/dosage records", genotypes)
    print("Not decoded/unsupported is UNKNOWN, not proof that genotypes or effects are absent.")
    print("Target-cohort effect-allele dosage: UNRESOLVED (no target cohort identified).")
    print(
        "Scientifically validated signed BETA and EA for one specified skin-aging PRS: UNRESOLVED; none "
        "certified."
    )
    print(
        "Potentially READY after harmonization alone: none certified; phenotype/scale verification and "
        "sample calls remain required."
    )
    table(
        [
            "rsID",
            "Domain",
            "GWAS records",
            "Distinct traits/studies",
            "Allele candidates",
            "Numeric effects",
            "same-association candidates",
            "reference",
            "confirmed calls",
        ],
        [
            (
                s,
                domains[s],
                len(gwas.get(s, [])),
                str(len({a["trait"] for a in gwas.get(s, [])}))
                + "/"
                + str(len({(a["pubmed"], a["study"]) for a in gwas.get(s, [])})),
                int(s in candidate_ea),
                int(s in numeric),
                int(s in candidate_pairs),
                "unique" if s in reference_covered else "missing/ambiguous",
                int(s in genotypes),
            )
            for s in sorted(panel)
        ],
    )

    print("\nD. Scientific compatibility")
    print(
        "A shared biological domain does not define one statistical phenotype. Do not sum weights across "
        "traits."
    )
    print(
        "Studies of the same named phenotype also require compatible phenotype coding, units, ancestry "
        "and models."
    )
    print(
        "Positive Catalog values with 'decrease' text are magnitudes: signed effects require "
        "verification; none inferred here."
    )
    print(
        "OR must be explicitly identified and positive before ln(OR) conversion; unlabelled CI brackets "
        "do not prove OR."
    )
    print(
        "P-values, SNP_PRIORITY_SCORE, QTL scores, sample counts and population frequencies are not PRS "
        "weights/dosages."
    )
    print(
        f"Reference sample count from PSAM: {psam.scanned if psam else 'unknown'}; reference individuals "
        f"differ from a target cohort."
    )
    print(
        "Genome build: GTEx rs_id_dbSNP155_GRCh38p13 / variant_id b38 are build clues; Catalog build is "
        "undeclared."
    )
    print("GRCh38 reference contig evidence:")
    for source in sources:
        if source.path == Path(str(prefix) + ".pvar").resolve():
            print(
                "  "
                + next(
                    (x for x in source.metadata if "248956422" in x or "GRCh38" in x),
                    "No decisive GRCh38 header clue; configured build alone not proof",
                )
            )
    coord_equal = set()
    coord_different = set()
    allele_matches = set()
    for s, aa in gwas.items():
        if s not in reference_covered:
            continue
        r = reference[s][0]
        for a in aa:
            row = a["row"]
            if present(row.get("CHR_ID", "")) and number(row.get("CHR_POS")) is not None:
                same = str(row["CHR_ID"]).removeprefix("chr") == str(r.get("CHROM", "")).removeprefix(
                    "chr"
                ) and number(row["CHR_POS"]) == number(r.get("POS"))
                (coord_equal if same else coord_different).add(s)
            if a["candidate_ea"] and a["candidate_ea"] in {r.get("REF"), *r.get("ALT", "").split(",")}:
                allele_matches.add(s)
    print(
        f"Catalog/reference coordinate equality for at least one record: {len(coord_equal)} SNPs; "
        f"differing coordinates: {len(coord_different)} SNPs (sets may overlap)."
    )
    print(
        f"Catalog allele candidate present literally in reference REF/ALT: {len(allele_matches)} SNPs; "
        f"this does not establish orientation/build compatibility."
    )
    print(
        "Coordinate mismatches require build/variant reconciliation; palindromic alleles need strand and "
        "frequency evidence."
    )
    selected_path = Path(
        cfg.get("STEP1_OUTPUT", Path(cfg["RESULTS_DIR"]) / "01_filtered_gwas_snps.tsv")
    ).resolve()
    selected_source = next((s for s in sources if s.path == selected_path), None)
    print("\nPipeline-selected associations (Step 01; no alternative effect substituted):")
    selected_numeric = set()
    selected_candidates = set()
    selected_traits = Counter()
    selected_studies = set()
    selection_rows = []
    if selected_source:
        for s in sorted(panel):
            for row in selected_source.hits.get(s, []):
                trait = row.get("DISEASE_TRAIT", "")
                if args.trait and trait != args.trait:
                    continue
                selected_traits[trait] += 1
                selected_studies.add((row.get("PUBMEDID", ""), row.get("STUDY", "")))
                matches = [
                    a
                    for a in gwas.get(s, [])
                    if a["trait"] == trait
                    and a["pubmed"] == row.get("PUBMEDID", "")
                    and a["study"] == row.get("STUDY", "")
                    and a["row"].get("STRONGEST SNP-RISK ALLELE", "")
                    == row.get("STRONGEST_SNP_RISK_ALLELE", "")
                    and number(a["row"].get("P-VALUE")) is not None
                    and number(row.get("GWAS_P_VALUE")) is not None
                    and math.isclose(
                        number(a["row"].get("P-VALUE")),
                        number(row.get("GWAS_P_VALUE")),
                        rel_tol=1e-10,
                        abs_tol=0,
                    )
                ]
                if any(a["numeric"] for a in matches):
                    selected_numeric.add(s)
                if any(a["candidate_ea"] and a["numeric"] and not a["multi"] for a in matches):
                    selected_candidates.add(s)
                selection_rows.append(
                    [
                        s,
                        trait,
                        row.get("PUBMEDID", ""),
                        row.get("STRONGEST_SNP_RISK_ALLELE", ""),
                        "; ".join(
                            f"line {a['line']}: {a['effect'] or 'missing'} [{a['scale']}] {a['ci']}"
                            for a in matches
                        )
                        or "No exact Catalog association match",
                    ]
                )
    table(
        ["SNP", "selected trait", "PUBMEDID", "risk allele", "original effect records (all exact matches)"],
        selection_rows,
    )
    count("Numeric effects recovered for exact Step 01 selected associations", selected_numeric)
    count("Same selected association has allele candidate and numeric effect", selected_candidates)
    print(
        f"Selected distinct phenotype labels={len(selected_traits)}; study identities={len(selected_studies)}"
    )
    table(["Selected phenotype", "Panel associations"], sorted(selected_traits.items()))
    print("All matched Catalog effects remain distinct by source line, SNP, trait, PUBMEDID and STUDY.")
    print("Use --show-associations for the full ledger; no minimum-P-value choice is made by this audit.")
    if args.show_associations:
        table(
            [
                "SNP",
                "source line",
                "trait",
                "PUBMEDID",
                "study",
                "EA candidate",
                "raw effect",
                "scale",
                "direction/CI",
                "multi-SNP record",
            ],
            [
                (
                    s,
                    a["line"],
                    a["trait"],
                    a["pubmed"],
                    a["study"],
                    a["candidate_ea"] or "missing",
                    a["effect"] or "missing",
                    a["scale"],
                    a["ci"],
                    a["multi"],
                )
                for s in sorted(panel)
                for a in gwas.get(s, [])
            ],
        )

    print("\nCross-domain LD evidence (existing reports only; no LD recalculation):")
    pairs = {}
    for source in sources:
        if source.path.suffix != ".vcor":
            continue
        try:
            with text_open(source.path) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    a, b = row.get("ID_A", ""), row.get("ID_B", "")
                    r2 = number(row.get("UNPHASED_R2"))
                    if (
                        a in panel
                        and b in panel
                        and domains[a] != domains[b]
                        and r2 is not None
                        and r2 >= cfg.get("LD_R2_THRESHOLD", 0.2)
                    ):
                        pairs.setdefault(tuple(sorted((a, b))), (r2, source.path))
        except (OSError, csv.Error) as exc:
            print(f"Incomplete LD inspection: {source.path}: {exc}")
    table(
        ["SNP A", "SNP B", "r2", "Existing report"],
        [(a, b, r2, p) for (a, b), (r2, p) in sorted(pairs.items())],
    )
    print(
        f"Observed cross-domain pairs above threshold: {len(pairs)}; pairwise report scope does not "
        f"establish genome-wide independence."
    )

    print("\nE. Missing information")
    print(
        f"No numeric Catalog effect found for {n - len(numeric)} panel SNPs in the inspected "
        f"associations; exact selected-association gap={n - len(selected_numeric)}."
    )
    print(
        "Recoverable locally: original Catalog OR or BETA, risk-allele candidates, 95% CI (TEXT), "
        "phenotype, PUBMEDID/STUDY, coordinates and frequency."
    )
    print(
        "Still required: one target phenotype; confirmed effect type, signed direction, EA/OA and units; "
        "GWAS build/strand; ancestry and study compatibility."
    )
    print(
        "Reference PGEN contains individual-level genotypes, but extraction/call validation and "
        "effect-allele alignment are unresolved; target-cohort data are not established."
    )
    print(
        "Unsupported Parquet and header-only molecular files have UNKNOWN panel coverage, not zero coverage."
    )
    print(
        "Raw QTL effects can support molecular-trait assessments; they cannot replace skin-aging GWAS "
        "weights."
    )
    print(
        "Use --full-molecular to stream large pQTL tables, or --molecular-row-limit N for explicit "
        "bounded scans."
    )
    print(
        "No external data were queried; whether absent metadata are recoverable from original studies "
        "remains unresolved."
    )
    print("\nF. Final recommendation")
    assessment = (
        "PARTIALLY READY"
        if numeric or any(s.mapping.get("effect") for s in sources) or stored_genotypes or genotypes
        else "NOT READY"
    )
    print(f"{assessment}: inspect the confirmed attributes and unknown coverage above;")
    print("the existing multi-domain panel is NOT READY for a scientifically coherent skin-aging PRS.")
    print(
        "Next-stage inputs: final panel SNP; Step 01 phenotype/PUBMEDID/STUDY for provenance; raw "
        "Catalog SNPS,"
    )
    print(
        "STRONGEST SNP-RISK ALLELE, OR or BETA, 95% CI (TEXT), CHR_ID/CHR_POS and RISK ALLELE FREQUENCY "
        "as candidates;"
    )
    print("reference PVAR ID/REF/ALT/CHROM/POS with PSAM samples and PGEN calls for harmonization/LD.")
    print(
        "Phenotype-specific signed summary statistics and target genotypes may still need to be obtained "
        "if current inputs cannot establish them."
    )
    return 0


if __name__ == "__main__":
    # Avoid import caches as well as report/output files when run without -B.
    sys.dont_write_bytecode = True
    try:
        raise SystemExit(main())
    except (OSError, ValueError, csv.Error) as exc:
        print(
            f"Audit could not complete: {type(exc).__name__}: {exc}\nNOT READY: availability remains "
            f"unresolved.",
            file=sys.stderr,
        )
        raise SystemExit(1)
