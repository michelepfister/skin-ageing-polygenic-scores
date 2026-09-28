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
import re
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.utils import ensure_parent_dir, extract_rsids, get_logger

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
]


def _compile_gene_pattern(genes: list[str]) -> re.Pattern:
    escaped = sorted((re.escape(g) for g in genes), key=len, reverse=True)
    return re.compile(r"\b(?:" + "|".join(escaped) + r")\b", re.IGNORECASE)


def _compile_keyword_pattern(keywords: list[str]) -> re.Pattern:
    escaped = sorted((re.escape(k) for k in keywords), key=len, reverse=True)
    return re.compile("|".join(escaped), re.IGNORECASE)


def _parse_pvalue(value: str) -> float:
    """Parse a GWAS Catalog P-VALUE string to float, treating missing/invalid
    values as +inf so that rows with an unparseable p-value are never
    preferred over one with an actual reported p-value.
    """
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("inf")


def deduplicate_by_min_pvalue(matched_snps: pd.DataFrame) -> pd.DataFrame:
    """Resolve duplicate SNPs by keeping the association with the lowest p-value.

    The same rsID can be retained from more than one GWAS Catalog entry (e.g.
    reported in multiple studies). To give every downstream step exactly one
    row per unique SNP, only the association with the lowest ``GWAS_P_VALUE``
    is kept for each SNP.
    """
    if matched_snps.empty:
        return matched_snps

    working = matched_snps.copy()
    # Preserve every domain that selected a SNP while taking association
    # details (and PRIMARY_DOMAIN) from its strongest GWAS association.
    domain_tags: dict[str, str] = {}
    if "DOMAIN_TAGS" in working.columns:
        for snp, group in working.groupby("SNP", sort=False):
            tags = []
            for value in group["DOMAIN_TAGS"].fillna(""):
                for tag in str(value).split(";"):
                    tag = tag.strip()
                    if tag and tag not in tags:
                        tags.append(tag)
            domain_tags[snp] = "; ".join(tags)
    working["_pvalue_sort_key"] = working["GWAS_P_VALUE"].map(_parse_pvalue)
    working = working.sort_values("_pvalue_sort_key", ascending=True)
    deduplicated = working.drop_duplicates(subset="SNP", keep="first")
    deduplicated = deduplicated.drop(columns="_pvalue_sort_key")
    if domain_tags:
        deduplicated["DOMAIN_TAGS"] = deduplicated["SNP"].map(domain_tags)
    return deduplicated.sort_index().reset_index(drop=True)


def filter_gwas_catalog(
    gwas_catalog_file: Path = config.GWAS_CATALOG_FILE,
    domain_name: str = config.DEFAULT_DOMAIN_NAME,
    genes: list[str] | None = None,
    keywords: list[str] | None = None,
    chunksize: int = 200_000,
) -> pd.DataFrame:
    """Filter the GWAS Catalog and return one row per matched (study, rsID).

    A row is retained only if it matches a seed gene (in ``MAPPED_GENE`` or
    ``REPORTED GENE(S)``) *and* a keyword (in ``DISEASE/TRAIT``).
    """
    if genes is None or keywords is None:
        try:
            domain = config.BIOLOGICAL_DOMAINS[domain_name]
        except KeyError as exc:
            available = ", ".join(config.BIOLOGICAL_DOMAINS)
            raise ValueError(f"Unknown domain {domain_name!r}; available domains: {available}") from exc
        genes = genes if genes is not None else domain["genes"]
        keywords = keywords if keywords is not None else domain["keywords"]
    if not genes or not keywords:
        raise ValueError("genes and keywords must both contain at least one value")

    gene_pattern = _compile_gene_pattern(genes)
    keyword_pattern = _compile_keyword_pattern(keywords)

    matched_rows: list[dict] = []
    total_rows = 0

    reader = pd.read_csv(
        gwas_catalog_file,
        sep="\t",
        usecols=lambda c: c in USE_COLUMNS,
        dtype=str,
        chunksize=chunksize,
        low_memory=False,
        on_bad_lines="skip",
    )

    for chunk in reader:
        total_rows += len(chunk)
        for col in USE_COLUMNS:
            if col not in chunk.columns:
                chunk[col] = ""
        chunk = chunk.fillna("")

        gene_hit = chunk["MAPPED_GENE"].str.contains(gene_pattern, regex=True) | chunk[
            "REPORTED GENE(S)"
        ].str.contains(gene_pattern, regex=True)
        keyword_hit = chunk["DISEASE/TRAIT"].str.contains(keyword_pattern, regex=True)
        mask = gene_hit & keyword_hit
        if not mask.any():
            continue

        filtered = chunk[mask].copy()

        for record in filtered.to_dict("records"):
            gene_field = record["MAPPED_GENE"] or record["REPORTED GENE(S)"]
            rsids = extract_rsids(record["SNPS"])
            if not rsids:
                continue

            reasons = "gene match, keyword match"

            for rsid in rsids:
                matched_rows.append(
                    {
                        "SNP": rsid,
                        "GENE(S)": gene_field,
                        "DOMAIN_TAGS": domain_name,
                        "PRIMARY_DOMAIN": domain_name,
                        "DISEASE_TRAIT": record["DISEASE/TRAIT"],
                        "GWAS_P_VALUE": record["P-VALUE"],
                        "CHR_ID": record["CHR_ID"],
                        "CHR_POS": record["CHR_POS"],
                        "STRONGEST_SNP_RISK_ALLELE": record["STRONGEST SNP-RISK ALLELE"],
                        "PUBMEDID": record["PUBMEDID"],
                        "STUDY": record["STUDY"],
                        "MATCH_REASON": reasons,
                    }
                )

        logger.info("Scanned %d rows so far, %d matches retained", total_rows, len(matched_rows))

    result = pd.DataFrame(matched_rows, columns=OUTPUT_COLUMNS)
    logger.info(
        "Finished scanning %d GWAS Catalog rows, retained %d SNP associations",
        total_rows,
        len(result),
    )

    deduplicated = deduplicate_by_min_pvalue(result)
    n_duplicates_dropped = len(result) - len(deduplicated)
    if n_duplicates_dropped:
        logger.info(
            "Resolved %d duplicate SNP association(s) by keeping the lowest p-value; "
            "%d unique SNPs remain",
            n_duplicates_dropped,
            len(deduplicated),
        )
    return deduplicated


def filter_gwas_domains(
    gwas_catalog_file: Path = config.GWAS_CATALOG_FILE,
    domain_names: list[str] | tuple[str, ...] | None = None,
    chunksize: int = 200_000,
) -> pd.DataFrame:
    """Filter selected domains, merge their hits, and return one row per SNP.

    ``DOMAIN_TAGS`` contains all matching domains. ``PRIMARY_DOMAIN`` is the
    domain attached to the lowest-p-value association retained for the SNP.
    """
    names = list(domain_names) if domain_names is not None else list(config.DEFAULT_DOMAIN_NAMES)
    if not names:
        return pd.DataFrame(columns=OUTPUT_COLUMNS)
    frames = [
        filter_gwas_catalog(
            gwas_catalog_file=gwas_catalog_file,
            domain_name=name,
            chunksize=chunksize,
        )
        for name in names
    ]
    return deduplicate_by_min_pvalue(pd.concat(frames, ignore_index=True))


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
    args = parser.parse_args()

    result = filter_gwas_domains(
        gwas_catalog_file=args.gwas_catalog_file, domain_names=args.domains
    )
    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
