"""Step 2.1 - Filter GWAS Catalog for domain-relevant SNPs.

Reads the NHGRI-EBI GWAS Catalog associations file
(``gwas-catalog-download-associations-v1.0-full.tsv``) and retains
associations whose mapped/reported gene(s) match a predefined list of
domain genes *and* whose disease/trait description matches that domain's
keywords (see ``pipeline.config``). Both conditions are required so that
pleiotropic genes do not pull unrelated associations into the longevity set.

If the same SNP (rsID) is retained from more than one GWAS Catalog entry
(e.g. reported in several studies, or via both the mapped and reported gene
columns), duplicates are resolved by keeping only the association with the
lowest reported p-value for that SNP. This deduplication happens here, in
Step 2.1, before any of the downstream evidence-scoring steps run, so every
later step (skin expression, eQTL/pQTL, literature, pathway, final ranking)
operates on exactly one row per unique SNP.

Output: one row per unique SNP that passed the filter, written to
``results/01_filtered_gwas_snps.tsv``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from decimal import Decimal, InvalidOperation
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.utils import ensure_parent_dir, extract_rsids, file_identity, get_logger, sha256_file

logger = get_logger(__name__)

USE_COLUMNS = [
    "PUBMEDID",
    "STUDY",
    "DISEASE/TRAIT",
    "CHR_ID",
    "CHR_POS",
    "REPORTED GENE(S)",
    "MAPPED_GENE",
    "STRONGEST SNP-RISK ALLELE",
    "SNPS",
    "P-VALUE",
]

OUTPUT_COLUMNS = [
    "SNP",
    "GENE(S)",
    "DOMAIN_TAGS",
    "PRIMARY_DOMAIN",
    "DISEASE_TRAIT",
    "GWAS_P_VALUE",
    "CHR_ID",
    "CHR_POS",
    "STRONGEST_SNP_RISK_ALLELE",
    "PUBMEDID",
    "STUDY",
    "MATCH_REASON",
    "GWAS_P_VALUE_RAW",
    "GWAS_ASSOCIATION_ID",
]


def _compile_gene_pattern(genes: list[str]) -> re.Pattern:
    escaped = sorted((re.escape(g) for g in genes), key=len, reverse=True)
    return re.compile(r"\b(?:" + "|".join(escaped) + r")\b", re.IGNORECASE)


def _compile_keyword_pattern(keywords: list[str]) -> re.Pattern:
    escaped = sorted((re.escape(k) for k in keywords), key=len, reverse=True)
    return re.compile("|".join(escaped), re.IGNORECASE)


def _parse_pvalue(value: str) -> Decimal:
    """Rank invalid or missing p-values after all valid p-values."""
    try:
        number = Decimal(str(value))
    except InvalidOperation:
        return Decimal("Infinity")
    return number if number.is_finite() and 0 <= number <= 1 else Decimal("Infinity")


def _domain_key(name: str) -> tuple[int, str]:
    priority = config.DOMAIN_PRIORITY
    return (priority.index(name) if name in priority else len(priority), name)


def _join_tags(tags) -> str:
    return "; ".join(sorted(set(tags), key=_domain_key))


def deduplicate_by_min_pvalue(matched_snps: pd.DataFrame) -> pd.DataFrame:
    """Choose a reproducible association and collect all matching domains per SNP."""
    if matched_snps.empty:
        return matched_snps
    source_columns = {"DOMAIN_TAGS", "PRIMARY_DOMAIN", "GWAS_ASSOCIATION_ID", "SOURCE_RECORD_NUMBER"}
    preferred = ["DISEASE_TRAIT", "PUBMEDID", "STUDY", "STRONGEST_SNP_RISK_ALLELE"]
    semantic_columns = [column for column in preferred if column in matched_snps]
    semantic_columns += sorted(set(matched_snps.columns) - source_columns - set(preferred))
    working = matched_snps.assign(
        _pvalue=matched_snps["GWAS_P_VALUE"].map(_parse_pvalue),
        _semantic=list(
            matched_snps[semantic_columns].fillna("").astype(str).itertuples(index=False, name=None)
        ),
    )
    working["_domain"] = working.get("PRIMARY_DOMAIN", pd.Series("", index=working.index)).map(_domain_key)
    working = working.sort_values(["SNP", "_pvalue", "_semantic", "_domain"])
    selected = working.drop_duplicates("SNP").loc[:, matched_snps.columns].copy()
    if "DOMAIN_TAGS" in working:
        selected["DOMAIN_TAGS"] = selected["SNP"].map({
            snp: _join_tags(tag.strip() for value in group["DOMAIN_TAGS"].fillna("")
                            for tag in value.split(";") if tag.strip())
            for snp, group in working.groupby("SNP", sort=False)
        })
    return selected.reset_index(drop=True)


def _scan_catalog(
    path: Path, domains: dict[str, tuple[list[str], list[str]]], chunksize: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    patterns = {}
    for name, (genes, keywords) in domains.items():
        if not genes or not keywords:
            raise ValueError("genes and keywords must both contain at least one value")
        patterns[name] = (_compile_gene_pattern(genes), _compile_keyword_pattern(keywords))

    candidates, associations = [], []
    with path.open("rb") as handle:
        identity = file_identity(os.fstat(handle.fileno()))
        source_hash = sha256_file(handle)
        handle.seek(0)
        header = pd.read_csv(handle, sep="\t", nrows=0).columns.tolist()
        missing = set(USE_COLUMNS) - set(header)
        if missing:
            raise ValueError(f"Missing GWAS Catalog columns: {', '.join(sorted(missing))}")
        handle.seek(0)
        scanned = 0
        with pd.read_csv(handle, sep="\t", dtype=str, keep_default_na=False, chunksize=chunksize) as reader:
            for chunk in reader:
                matched_domains: dict[int, list[str]] = {}
                for name, (gene_pattern, keyword_pattern) in patterns.items():
                    gene_hit = chunk["MAPPED_GENE"].str.contains(gene_pattern) | chunk[
                        "REPORTED GENE(S)"
                    ].str.contains(gene_pattern)
                    trait_hit = chunk["DISEASE/TRAIT"].str.contains(keyword_pattern)
                    for index in chunk.index[gene_hit & trait_hit]:
                        matched_domains.setdefault(index, []).append(name)
                records = chunk.loc[list(matched_domains)].to_dict("records")
                for index, record in zip(matched_domains, records):
                    domains_for_record = sorted(matched_domains[index], key=_domain_key)
                    rsids = extract_rsids(record["SNPS"])
                    content = json.dumps(record, sort_keys=True, ensure_ascii=False)
                    record_number = index + 1
                    identity_text = f"{source_hash}:{record_number}:{content}"
                    association_id = hashlib.sha256(identity_text.encode()).hexdigest()
                    associations.append({
                        "GWAS_ASSOCIATION_ID": association_id,
                        "SOURCE_SHA256": source_hash,
                        "SOURCE_RECORD_NUMBER": record_number,
                        "MATCHED_DOMAIN_TAGS": _join_tags(domains_for_record),
                        "MATCHED_RSIDS": "; ".join(rsids),
                        **record,
                    })
                    raw_pvalue = record["P-VALUE"]
                    pvalue = raw_pvalue if _parse_pvalue(raw_pvalue).is_finite() else ""
                    for rsid in rsids:
                        candidates.append({
                            "SNP": rsid,
                            "GENE(S)": record["MAPPED_GENE"] or record["REPORTED GENE(S)"],
                            "DOMAIN_TAGS": _join_tags(domains_for_record),
                            "PRIMARY_DOMAIN": domains_for_record[0],
                            "DISEASE_TRAIT": record["DISEASE/TRAIT"],
                            "GWAS_P_VALUE": pvalue,
                            "CHR_ID": record["CHR_ID"],
                            "CHR_POS": record["CHR_POS"],
                            "STRONGEST_SNP_RISK_ALLELE": record["STRONGEST SNP-RISK ALLELE"],
                            "PUBMEDID": record["PUBMEDID"],
                            "STUDY": record["STUDY"],
                            "MATCH_REASON": "gene match, keyword match",
                            "GWAS_P_VALUE_RAW": raw_pvalue,
                            "GWAS_ASSOCIATION_ID": association_id,
                            "_association_content": content,
                        })
                scanned += len(chunk)
        if file_identity(os.fstat(handle.fileno())) != identity:
            raise RuntimeError(f"GWAS Catalog changed while being read: {path}")

    ledger_columns = ["GWAS_ASSOCIATION_ID", "SOURCE_SHA256", "SOURCE_RECORD_NUMBER",
                      "MATCHED_DOMAIN_TAGS", "MATCHED_RSIDS", *header]
    ledger = pd.DataFrame(associations, columns=ledger_columns).sort_values("SOURCE_RECORD_NUMBER")
    matched = pd.DataFrame(candidates, columns=[*OUTPUT_COLUMNS, "_association_content"])
    selected = deduplicate_by_min_pvalue(matched).loc[:, OUTPUT_COLUMNS]
    logger.info("Scanned %d GWAS records, matched %d associations and retained %d SNPs",
                scanned, len(ledger), len(selected))
    return selected, ledger


def filter_gwas_catalog(
    gwas_catalog_file: Path = config.GWAS_CATALOG_FILE,
    domain_name: str = config.DEFAULT_DOMAIN_NAME,
    genes: list[str] | None = None,
    keywords: list[str] | None = None,
    chunksize: int = 200_000,
) -> pd.DataFrame:
    """Apply one domain's gene and trait filters and return one row per SNP."""
    if genes is None or keywords is None:
        if domain_name not in config.BIOLOGICAL_DOMAINS:
            raise ValueError(f"Unknown domain {domain_name!r}")
        domain = config.BIOLOGICAL_DOMAINS[domain_name]
        genes = genes if genes is not None else domain["genes"]
        keywords = keywords if keywords is not None else domain["keywords"]
    selected, _ = _scan_catalog(Path(gwas_catalog_file), {domain_name: (genes, keywords)}, chunksize)
    return selected


def filter_gwas_domains(
    gwas_catalog_file: Path = config.GWAS_CATALOG_FILE,
    domain_names: list[str] | tuple[str, ...] | None = None,
    chunksize: int = 200_000,
    ledger_path: Path | None = None,
) -> pd.DataFrame:
    """Filter domains in one scan and optionally retain their pre-deduplication associations."""
    names = config.DEFAULT_DOMAIN_NAMES if domain_names is None else domain_names
    domains = {}
    for name in sorted(set(names), key=_domain_key):
        if name not in config.BIOLOGICAL_DOMAINS:
            raise ValueError(f"Unknown domain {name!r}")
        domain = config.BIOLOGICAL_DOMAINS[name]
        domains[name] = (domain["genes"], domain["keywords"])
    if not domains and ledger_path is None:
        return pd.DataFrame(columns=OUTPUT_COLUMNS)
    if ledger_path is not None and ledger_path.resolve() == Path(gwas_catalog_file).resolve():
        raise ValueError("GWAS Catalog and association ledger paths must be distinct")
    selected, ledger = _scan_catalog(Path(gwas_catalog_file), domains, chunksize)
    if ledger_path is not None:
        ensure_parent_dir(ledger_path)
        ledger.to_csv(ledger_path, sep="\t", index=False)
    return selected


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--domains",
        nargs="+",
        choices=list(config.BIOLOGICAL_DOMAINS),
        default=list(config.DEFAULT_DOMAIN_NAMES),
        help="Biological domain(s) to filter (default: all longevity domains)",
    )
    parser.add_argument(
        "--gwas-catalog-file",
        type=Path,
        default=config.GWAS_CATALOG_FILE,
        help="Path to gwas-catalog-download-associations-v1.0-full.tsv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=config.STEP1_OUTPUT,
        help="Path to the output TSV file",
    )
    parser.add_argument("--ledger", type=Path, default=config.STEP1_ASSOCIATIONS)
    args = parser.parse_args()
    if len({path.resolve() for path in (args.gwas_catalog_file, args.output, args.ledger)}) != 3:
        parser.error("GWAS Catalog, SNP table and association ledger paths must be distinct")

    result = filter_gwas_domains(
        gwas_catalog_file=args.gwas_catalog_file, domain_names=args.domains, ledger_path=args.ledger
    )
    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
