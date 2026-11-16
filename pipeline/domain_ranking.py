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
from pipeline.snp_priority_score import validate_snps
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
    if score_col not in final_scores and score_col == "FINAL_SCORE" and "SNP_PRIORITY_SCORE" in final_scores:
        score_col = "SNP_PRIORITY_SCORE"
    validate_snps(final_scores)
    for column in (domain_col, score_col, tie_breaker_col):
        if column not in final_scores:
            raise ValueError(f"Missing required column: {column}")
    if final_scores[domain_col].isna().any() or final_scores[domain_col].astype(str).str.strip().eq("").any():
        raise ValueError("PRIMARY_DOMAIN must be present for every SNP; no domain is inferred")
    scores = pd.to_numeric(final_scores[score_col], errors="coerce")
    if scores.isin([float("inf"), -float("inf")]).any() or (
        scores.isna() & final_scores[score_col].notna()
    ).any():
        raise ValueError("Biological scores must be finite or missing")
    if final_scores.empty:
        result = final_scores.copy()
        for column in DOMAIN_RANKING_COLUMNS:
            result[column] = pd.Series(dtype="float64" if "PERCENTILE" in column else "int64")
        return result

    result = final_scores.copy().reset_index(drop=True)
    result[score_col] = scores.to_numpy()
    result["__row_order__"] = range(len(result))
    ranked_frames: list[pd.DataFrame] = []

    for _, group in result.groupby(domain_col, dropna=False, sort=True):
        ordered = group.sort_values(
            [score_col, tie_breaker_col],
            ascending=[False, True],
            na_position="last",
            kind="mergesort",
        ).copy()
        domain_size = len(ordered)
        missing_rank = max(1, int(ordered[score_col].notna().sum()) + 1)
        ranks: list[int] = []
        percentiles: list[float] = []
        prev_score = None
        current_rank = 0

        for score in ordered[score_col].tolist():
            if pd.isna(score):
                ranks.append(missing_rank)
                percentiles.append(1.0 if domain_size == 1 else 0.0)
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
    return ranked.sort_values(
        [domain_col, "DOMAIN_RANK", tie_breaker_col], kind="mergesort"
    ).drop(columns="__row_order__").reset_index(drop=True)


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
