"""Step 7 - Rank SNPs within each PRIMARY_DOMAIN.

This stage keeps the biological score from Step 6 unchanged and adds a
within-domain ranking layer for the domain-associated SNPs. It is designed
for transparent, deterministic comparisons inside a biological mechanism.

The ranking rules are intentionally simple and explicit:

* domain members are ranked by SNP_PRIORITY_SCORE descending;
* tied scores share the same DOMAIN_RANK (competition ranking);
* the final tie-breaker is SNP ID ascending for deterministic ordering;
* missing SNP_PRIORITY_SCORE values are treated as last and assigned a percentile of
  0.0 in multi-SNP domains. A singleton has rank 1 and percentile 1.0;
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
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table

logger = get_logger(__name__)

DOMAIN_RANKING_COLUMNS = [
    "DOMAIN_RANK",
    "DOMAIN_PERCENTILE",
    "DOMAIN_SIZE",
]


def rank_snps_within_domain(
    final_scores: pd.DataFrame,
    domain_col: str = "PRIMARY_DOMAIN",
    score_col: str = "SNP_PRIORITY_SCORE",
    tie_breaker_col: str = "SNP",
) -> pd.DataFrame:
    """Return a copy of the final-score table with per-domain ranking metrics."""
    if not final_scores.columns.is_unique:
        raise ValueError("Ranking input column names must be unique")
    validate_snps(final_scores)
    for column in (domain_col, tie_breaker_col):
        values = final_scores[column]
        if values.isna().any() or values.astype(str).str.strip().eq("").any():
            raise ValueError(f"{column} must contain nonempty identifiers")

    numeric = pd.to_numeric(final_scores[score_col].replace("", None), errors="raise")
    if numeric.isin([float("inf"), -float("inf")]).any():
        raise ValueError(f"{score_col} must be finite or missing")

    keys = pd.DataFrame({
        "domain": final_scores[domain_col].astype(str).to_numpy(),
        "score": numeric.to_numpy(),
        "tie": final_scores[tie_breaker_col].astype(str).to_numpy(),
        "snp": final_scores["SNP"].astype(str).to_numpy(),
    })
    keys = keys.sort_values(["domain", "score", "tie", "snp"], ascending=[True, False, True, True])
    groups = keys.groupby("domain", sort=False)["score"]
    rank = groups.rank(method="min", na_option="bottom", ascending=False).astype(int)
    size = groups.transform("size")
    percentile = 1 - (rank - 1) / (size - 1).clip(lower=1)
    percentile = percentile.mask(keys["score"].isna() & size.gt(1), 0.0)

    result = final_scores.iloc[keys.index].copy()
    result["DOMAIN_RANK"] = rank.to_numpy()
    result["DOMAIN_PERCENTILE"] = percentile.to_numpy()
    result["DOMAIN_SIZE"] = size.to_numpy()
    return result.reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=config.STEP6_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP7_OUTPUT)
    args = parser.parse_args()

    final_scores = read_snp_table(args.input)
    result = rank_snps_within_domain(final_scores)

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
