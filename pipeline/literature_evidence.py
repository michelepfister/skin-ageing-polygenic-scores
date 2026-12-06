"""Step 2.4a - PubMed literature evidence.

PubMed searches are performed with a custom Python script
(``pipeline.pubmed_client``) using gene-specific searches combined with
balanced terms from all eight skin-aging/longevity domains (see
``pipeline.config.PUBMED_CONTEXT_KEYWORDS_BY_DOMAIN``). Each domain supplies
the same number of terms. A query has the following general form:

    GENE[Title/Abstract] AND (
        "DNA damage"[Title/Abstract]
        OR "mitochondrial dysfunction"[Title/Abstract]
        OR "cellular senescence"[Title/Abstract]
        OR ... terms from the other five peer domains ...
    )

Each gene is scored using predefined PubMed hit-count categories. Because
publication counts are highly skewed, broad order-of-magnitude thresholds are
used: 0 hits = 0, 1-10 hits = 1, 11-100 hits = 2, and >100 hits = 3
(``pipeline.config.LITERATURE_SCORE_BINS``).

This score is a semi-quantitative indicator of available literature support
and not proof of direct biological relevance. It is computed **once per
gene, not per SNP**: a PubMed search targets a gene symbol, not an rsID, so
every SNP that maps to the same gene(s) is assigned that gene's score (see
``pipeline.snp_priority_score``, which takes the maximum gene-level score across a
SNP's mapped genes).

Output: one row per gene, written to ``results/04_literature_evidence.tsv``.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.pubmed_client import get_literature_evidence
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table, split_genes

logger = get_logger(__name__)

OUTPUT_COLUMNS = ["GENE", "PUBMED_HIT_COUNT", "TOP_PUBMED_IDS", "LITERATURE_SCORE", "PUBMED_LOOKUP_STATUS"]


def literature_score(hit_count: int) -> int:
    for lower_bound, score in config.LITERATURE_SCORE_BINS:
        if hit_count >= lower_bound:
            return score
    raise AssertionError("LITERATURE_SCORE_BINS must include a bin covering 0 hits")


def collect_genes_of_interest(filtered_snps: pd.DataFrame) -> list[str]:
    genes: dict[str, None] = {}
    for gene_field in filtered_snps["GENE(S)"].fillna(""):
        for gene in split_genes(gene_field):
            genes.setdefault(gene, None)
    return list(genes.keys())


def score_literature_evidence(
    filtered_snps: pd.DataFrame,
    cache_file: Path = config.PUBMED_CACHE_FILE,
    use_cache: bool = True,
) -> pd.DataFrame:
    genes = collect_genes_of_interest(filtered_snps)
    logger.info("Querying PubMed literature evidence for %d genes", len(genes))

    statuses: dict[str, str] = {}
    evidence = get_literature_evidence(genes, cache_file=cache_file, use_cache=use_cache, statuses=statuses)

    rows = []
    for gene in genes:
        hit_count, top_ids = evidence.get(gene, (0, []))
        rows.append(
            {
                "GENE": gene,
                "PUBMED_HIT_COUNT": hit_count,
                "TOP_PUBMED_IDS": ", ".join(top_ids),
                "LITERATURE_SCORE": literature_score(hit_count),
                "PUBMED_LOOKUP_STATUS": statuses.get(gene, "unknown"),
            }
        )

    result = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    result = result.sort_values("PUBMED_HIT_COUNT", ascending=False).reset_index(drop=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filtered-snps", type=Path, default=config.STEP1_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP4_OUTPUT)
    parser.add_argument("--no-cache", action="store_true", help="Disable the PubMed results cache")
    args = parser.parse_args()

    filtered_snps = read_snp_table(args.filtered_snps)
    result = score_literature_evidence(filtered_snps, use_cache=not args.no_cache)

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
