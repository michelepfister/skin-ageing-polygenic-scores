"""Step 7 - Rank SNPs within each PRIMARY_DOMAIN.

This stage keeps the biological score from Step 6 unchanged and adds a
within-domain ranking layer for the domain-associated SNPs. It is designed
for transparent, deterministic comparisons inside a biological mechanism.

The ranking rules are intentionally simple and explicit:

* domain members are ranked by FINAL_SCORE descending;
* tied scores share the same DOMAIN_RANK (competition ranking);
* the final tie-breaker is SNP ID ascending for deterministic ordering;
* missing FINAL_SCORE values are treated as last and assigned a percentile of
  0.0 so they do not inflate the domain percentile distribution;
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
from pipeline.final_score import OUTPUT_COLUMNS
from pipeline.utils import ensure_parent_dir, get_logger

logger = get_logger(__name__)

DOMAIN_RANKING_COLUMNS = [
    "DOMAIN_RANK",
    "DOMAIN_PERCENTILE",
    "DOMAIN_SIZE",
]


def _score_percentile(domain_rank: int, domain_size: int) -> float:
    if domain_size <= 1:
        return 1.0
    return 1.0 - ((domain_rank - 1) / (domain_size - 1))


def rank_snps_within_domain(
    final_scores: pd.DataFrame,
    domain_col: str = "PRIMARY_DOMAIN",
    score_col: str = "FINAL_SCORE",
    tie_breaker_col: str = "SNP",
) -> pd.DataFrame:
    """Return a copy of the final-score table with per-domain ranking metrics."""
    if final_scores.empty:
        result = final_scores.copy()
        for column in DOMAIN_RANKING_COLUMNS:
            result[column] = pd.Series(dtype="float64" if "PERCENTILE" in column else "int64")
        return result

    result = final_scores.copy().reset_index(drop=True)
    result["__row_order__"] = range(len(result))
    ranked_frames: list[pd.DataFrame] = []

    for _, group in result.groupby(domain_col, dropna=False, sort=False):
        ordered = group.sort_values(
            [score_col, tie_breaker_col],
            ascending=[False, True],
            na_position="last",
            kind="mergesort",
        ).copy()
        domain_size = len(ordered)
        ranks: list[int] = []
        percentiles: list[float] = []
        prev_score = None
        current_rank = 0

        for score in ordered[score_col].tolist():
            if pd.isna(score):
                ranks.append(domain_size)
                percentiles.append(0.0)
                continue

            if prev_score is None or score != prev_score:
                current_rank = len(ranks) + 1
                prev_score = score

            ranks.append(current_rank)
            percentiles.append(_score_percentile(current_rank, domain_size))

        ordered["DOMAIN_RANK"] = ranks
        ordered["DOMAIN_PERCENTILE"] = percentiles
        ordered["DOMAIN_SIZE"] = domain_size
        ranked_frames.append(ordered)

    ranked = pd.concat(ranked_frames, ignore_index=True)
    ranked = ranked.sort_values("__row_order__", kind="mergesort").reset_index(drop=True)
    return ranked.drop(columns="__row_order__").reindex(columns=OUTPUT_COLUMNS + DOMAIN_RANKING_COLUMNS)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=config.STEP6_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP7_OUTPUT)
    args = parser.parse_args()

    final_scores = pd.read_csv(args.input, sep="\t", dtype={"SNP": str})
    result = rank_snps_within_domain(final_scores)

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
