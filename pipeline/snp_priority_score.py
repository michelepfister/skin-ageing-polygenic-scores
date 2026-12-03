"""Step 6 - SNP priority score for non-filtering biological prioritization.

For each SNP, evidence scores from Reactome pathway relevance, eQTL support,
pQTL support, skin RNA expression, and PubMed literature support are
integrated into a weighted SNP priority score:

    SNP priority score = 2 x pathway score + 1.5 x eQTL score + 1.5 x pQTL score
                       + skin expression score + 0.5 x literature score

Gene-level evidence (pathway, skin expression, literature) is looked up per
gene named in the SNP's GENE(S) field; when a SNP maps to more than one gene,
the maximum score across those genes is used for each evidence layer (i.e. a
SNP benefits from the best-supported gene at its locus for each layer).

SNPs are ranked from highest to lowest SNP priority score. A simple heuristic then
buckets the ranked list into High / Medium / Low priority tiers (see
``pipeline.config.PRIORITY_HIGH_FRACTION`` / ``PRIORITY_MEDIUM_FRACTION``).

Output: one row per SNP, written to ``results/06_snp_priority_score.tsv``.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table, split_genes

logger = get_logger(__name__)

OUTPUT_COLUMNS = [
    "RANK",
    "SNP",
    "GENE(S)",
    "DOMAIN_TAGS",
    "PRIMARY_DOMAIN",
    "SNP_PRIORITY_SCORE",
    "PATHWAY_SCORE",
    "EQTL_SCORE",
    "PQTL_SCORE",
    "SKIN_EXPRESSION_SCORE",
    "LITERATURE_SCORE",
    "PRIORITY",
    "MAIN_REASON",
]

_LAYER_LABELS = {
    "pathway_score": "pathway",
    "eqtl_score": "eQTL",
    "pqtl_score": "pQTL",
    "skin_expression_score": "skin expression",
    "literature_score": "literature",
}


def validate_snps(frame: pd.DataFrame) -> None:
    """Reject ambiguous identifiers rather than silently dropping SNPs."""
    if "SNP" not in frame:
        raise ValueError("Missing required SNP column")
    ids = frame["SNP"]
    if ids.isna().any() or ids.astype(str).str.strip().eq("").any() or ids.duplicated().any():
        raise ValueError("SNP identifiers must be nonempty and unique")


def _evidence_score(value) -> float:
    # Missing support contributes zero, without changing the original evidence.
    if pd.isna(value) or value == "":
        return 0.0
    score = float(value)
    if not math.isfinite(score) or not 0 <= score <= 3:
        raise ValueError("Evidence scores must be finite and in [0, 3]")
    return score


def _gene_lookup(frame: pd.DataFrame, column: str) -> dict:
    values = frame[["GENE", column]].copy()
    values[column] = values[column].map(_evidence_score)
    # Multiple tissue records are aggregated independently of input row order.
    return values.groupby("GENE")[column].max().to_dict()


def _max_gene_score(genes: list[str], lookup: dict[str, int]) -> int:
    scores = [lookup.get(gene, 0) for gene in genes]
    return max(scores) if scores else 0


def _main_reason(scores: dict[str, int]) -> str:
    weighted = {
        layer: config.SNP_PRIORITY_SCORE_WEIGHTS[layer] * score
        for layer, score in scores.items() if score > 0
    }
    if len(weighted) == len(scores):
        return "Supported by all five evidence layers"
    if not weighted:
        return "No supporting evidence found"

    top_layers = sorted(weighted, key=weighted.get, reverse=True)[:3]
    labels = [_LAYER_LABELS[layer] for layer in top_layers]
    return f"Supported by {', '.join(labels)} evidence"


def _assign_priority(n_rows: int) -> list[str]:
    high_count = math.ceil(n_rows * config.PRIORITY_HIGH_FRACTION)
    medium_count = math.ceil(n_rows * config.PRIORITY_MEDIUM_FRACTION)
    high_count = min(high_count, n_rows)
    medium_count = min(medium_count, n_rows - high_count)
    low_count = n_rows - high_count - medium_count
    return ["High"] * high_count + ["Medium"] * medium_count + ["Low"] * low_count


def calculate_snp_priority_scores(
    eqtl_pqtl_evidence: pd.DataFrame,
    skin_expression: pd.DataFrame,
    literature_evidence: pd.DataFrame,
    pathway_evidence: pd.DataFrame,
) -> pd.DataFrame:
    validate_snps(eqtl_pqtl_evidence)
    skin_lookup = _gene_lookup(skin_expression, "SKIN_EXPRESSION_SCORE")
    literature_lookup = _gene_lookup(literature_evidence, "LITERATURE_SCORE")
    legacy_pathways = "PRIMARY_DOMAIN" not in pathway_evidence
    if legacy_pathways:
        logger.warning("Using legacy gene-only pathway scores. Rerun Step 5 for domain-specific scores.")
        pathway_lookups = {None: _gene_lookup(pathway_evidence, "PATHWAY_SCORE")}
    else:
        if "PRIMARY_DOMAIN" not in eqtl_pqtl_evidence or not eqtl_pqtl_evidence["PRIMARY_DOMAIN"].isin(
            config.BIOLOGICAL_DOMAINS
        ).all():
            raise ValueError("Domain-specific pathway scoring requires a valid PRIMARY_DOMAIN for each SNP")
        if not pathway_evidence["PRIMARY_DOMAIN"].isin(config.BIOLOGICAL_DOMAINS).all():
            raise ValueError("Pathway evidence contains an unknown PRIMARY_DOMAIN")
        pathway_lookups = {
            domain: _gene_lookup(group, "PATHWAY_SCORE")
            for domain, group in pathway_evidence.groupby("PRIMARY_DOMAIN")
        }

    rows = []
    for _, record in eqtl_pqtl_evidence.iterrows():
        genes = split_genes(record["GENE(S)"])
        pathway_domain = None if legacy_pathways else record["PRIMARY_DOMAIN"]

        scores = {
            "pathway_score": _max_gene_score(genes, pathway_lookups.get(pathway_domain, {})),
            "eqtl_score": _evidence_score(record["EQTL_SCORE"]),
            "pqtl_score": _evidence_score(record["PQTL_SCORE"]),
            "skin_expression_score": _max_gene_score(genes, skin_lookup),
            "literature_score": _max_gene_score(genes, literature_lookup),
        }
        snp_priority_score = sum(
            config.SNP_PRIORITY_SCORE_WEIGHTS[layer] * score for layer, score in scores.items()
        )

        rows.append(
            {
                **record.to_dict(),
                "SNP": record["SNP"],
                "GENE(S)": record["GENE(S)"],
                "DOMAIN_TAGS": record.get("DOMAIN_TAGS", pd.NA),
                "PRIMARY_DOMAIN": record.get("PRIMARY_DOMAIN", pd.NA),
                "SNP_PRIORITY_SCORE": snp_priority_score,
                "PATHWAY_SCORE": scores["pathway_score"],
                "SKIN_EXPRESSION_SCORE": scores["skin_expression_score"],
                "LITERATURE_SCORE": scores["literature_score"],
                "MAIN_REASON": _main_reason(scores),
            }
        )

    result = pd.DataFrame(rows, columns=list(dict.fromkeys([*eqtl_pqtl_evidence.columns, *OUTPUT_COLUMNS])))
    result = result.sort_values(
        ["SNP_PRIORITY_SCORE", "SNP"], ascending=[False, True]
    ).reset_index(drop=True)
    result["RANK"] = range(1, len(result) + 1)
    result["PRIORITY"] = _assign_priority(len(result))
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eqtl-pqtl-evidence", type=Path, default=config.STEP3_OUTPUT)
    parser.add_argument("--skin-expression", type=Path, default=config.STEP2_OUTPUT)
    parser.add_argument("--literature-evidence", type=Path, default=config.STEP4_OUTPUT)
    parser.add_argument("--pathway-evidence", type=Path, default=config.STEP5_OUTPUT)
    parser.add_argument("--output", type=Path, default=config.STEP6_OUTPUT)
    args = parser.parse_args()

    eqtl_pqtl_evidence = read_snp_table(args.eqtl_pqtl_evidence)
    skin_expression = pd.read_csv(args.skin_expression, sep="\t")
    literature_evidence = pd.read_csv(args.literature_evidence, sep="\t")
    pathway_evidence = pd.read_csv(args.pathway_evidence, sep="\t")

    result = calculate_snp_priority_scores(
        eqtl_pqtl_evidence, skin_expression, literature_evidence, pathway_evidence
    )

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
