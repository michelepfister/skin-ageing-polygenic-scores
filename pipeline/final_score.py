"""Step 6 - final evidence score, compatible with the legacy score API."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.snp_priority_score import calculate_snp_priority_scores
from pipeline.utils import ensure_parent_dir, get_logger

logger = get_logger(__name__)

OUTPUT_COLUMNS = [
    "RANK", "SNP", "GENE(S)", "DOMAIN_TAGS", "PRIMARY_DOMAIN", "FINAL_SCORE",
    "PATHWAY_SCORE", "EQTL_SCORE", "PQTL_SCORE", "SKIN_EXPRESSION_SCORE",
    "LITERATURE_SCORE", "PRIORITY", "MAIN_REASON",
]


def calculate_final_scores(
    eqtl_pqtl_evidence: pd.DataFrame,
    skin_expression: pd.DataFrame,
    literature_evidence: pd.DataFrame,
    pathway_evidence: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate final scores while retaining the legacy score column."""
    result = calculate_snp_priority_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )
    result["FINAL_SCORE"] = result["SNP_PRIORITY_SCORE"]
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eqtl-pqtl-evidence", type=Path, default=config.STEP3_OUTPUT)
    parser.add_argument("--skin-expression", type=Path, default=config.STEP2_OUTPUT)
    parser.add_argument("--literature-evidence", type=Path, default=config.STEP4_OUTPUT)
    parser.add_argument("--pathway-evidence", type=Path, default=config.STEP5_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP6_OUTPUT)
    args = parser.parse_args()
    result = calculate_final_scores(
        pd.read_csv(args.eqtl_pqtl_evidence, sep="\t", dtype={"SNP": str, "GENE(S)": str}),
        pd.read_csv(args.skin_expression, sep="\t"),
        pd.read_csv(args.literature_evidence, sep="\t"),
        pd.read_csv(args.pathway_evidence, sep="\t"),
    )
    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
