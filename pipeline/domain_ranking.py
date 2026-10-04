"""Step 7 - Rank SNPs within each PRIMARY_DOMAIN.

This stage keeps the biological score from Step 6 unchanged and adds a
within-domain ranking layer for the domain-associated SNPs. It is designed
for transparent, deterministic comparisons inside a biological mechanism.

The ranking rules are intentionally simple and explicit:

* domain members are ranked by SNP_PRIORITY_SCORE descending;
* tied scores share the same DOMAIN_RANK (competition ranking);
* the final tie-breaker is SNP ID ascending for deterministic ordering;
* missing SNP_PRIORITY_SCORE values are treated as last and assigned a percentile of
  0.0 (except singleton domains, which always receive 1.0);
* DOMAIN_PERCENTILE is scaled to the interval [0.0, 1.0], with the best-scoring
  SNP(s) in a domain receiving 1.0.

The output preserves the original Step 6 columns and adds:

* DOMAIN_RANK
* DOMAIN_PERCENTILE
* DOMAIN_SIZE
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.snp_priority_score import validate_snps
from pipeline.utils import ensure_parent_dir, get_logger

logger = get_logger(__name__)

DOMAIN_RANKING_COLUMNS = [
    "DOMAIN_RANK",
    "DOMAIN_PERCENTILE",
    "DOMAIN_SIZE",
]


def rank_snps_within_domain(
    snp_priority_scores: pd.DataFrame,
    domain_col: str = "PRIMARY_DOMAIN",
    score_col: str = "SNP_PRIORITY_SCORE",
    tie_breaker_col: str = "SNP",
) -> pd.DataFrame:
    """Return a copy of the SNP priority score table with per-domain ranking metrics."""
    validate_snps(snp_priority_scores)
    for column in (domain_col, score_col, tie_breaker_col):
        if column not in snp_priority_scores:
            raise ValueError(f"Missing required column: {column}")
    result = snp_priority_scores.copy().reset_index(drop=True)
    if result[domain_col].isna().any() or result[domain_col].astype(str).str.strip().eq("").any():
        raise ValueError("PRIMARY_DOMAIN must be present for every SNP; no domain is inferred")
    scores = pd.to_numeric(result[score_col], errors="raise")
    if scores.isin([float("inf"), -float("inf")]).any():
        raise ValueError("Biological scores must be finite or missing")
    groups = scores.groupby(result[domain_col], sort=False, observed=True)
    size = groups.transform("size").astype("int64")
    rank = groups.rank(method="min", ascending=False, na_option="bottom").astype("int64")
    percentile = 1.0 - (rank - 1) / (size - 1).where(size > 1, 1)
    percentile = percentile.mask(scores.isna(), 0.0).mask(size == 1, 1.0)
    result["DOMAIN_RANK"] = rank
    result["DOMAIN_PERCENTILE"] = percentile
    result["DOMAIN_SIZE"] = size
    return result.sort_values(
        [domain_col, "DOMAIN_RANK", tie_breaker_col], kind="mergesort"
    ).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=config.STEP6_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP7_OUTPUT)
    args = parser.parse_args()

    snp_priority_scores = pd.read_csv(args.input, sep="\t", dtype={"SNP": str})
    result = rank_snps_within_domain(snp_priority_scores)

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
