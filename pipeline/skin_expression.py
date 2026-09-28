"""Step 2.2 - Skin expression evidence.

Reads Human Protein Atlas / GTEx RNA expression data
(``rna_tissue_gtex.tsv``), extracts skin nTPM values for the genes retained
in Step 2.1, and scores them using predefined nTPM categories.

Genes with nTPM < 1 are considered very weakly expressed or not detected.
Genes with nTPM >= 1 are assigned to broad order-of-magnitude categories:
1-9.9 (Low), 10-99.9 (Moderate) and >=100 (High).

Genes that are not present in the skin-tissue rows of the input file (e.g.
pseudogenes without a Human Protein Atlas record) are skipped, since no
supporting expression evidence is available for them.

Output: one row per gene, written to ``results/02_skin_expression_scores.tsv``.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.utils import ensure_parent_dir, get_logger, split_genes

logger = get_logger(__name__)

OUTPUT_COLUMNS = ["GENE", "TISSUE", "NTPM", "EXPRESSION_CATEGORY", "SKIN_EXPRESSION_SCORE"]


def categorize_expression(ntpm: float) -> tuple[str, int]:
    """Map an nTPM value to (category label, score) using config.SKIN_EXPRESSION_BINS."""
    for upper_bound, label, score in config.SKIN_EXPRESSION_BINS:
        if ntpm < upper_bound:
            return label, score
    # Unreachable: the last bin's upper bound is +inf.
    raise AssertionError("SKIN_EXPRESSION_BINS must end with an unbounded (inf) tier")


def collect_genes_of_interest(filtered_snps: pd.DataFrame) -> list[str]:
    genes: dict[str, None] = {}
    for gene_field in filtered_snps["GENE(S)"].fillna(""):
        for gene in split_genes(gene_field):
            genes.setdefault(gene, None)
    return list(genes.keys())


def score_skin_expression(
    filtered_snps: pd.DataFrame,
    rna_tissue_file: Path = config.RNA_TISSUE_FILE,
    tissue: str = config.TISSUE_OF_INTEREST,
) -> pd.DataFrame:
    genes_of_interest = collect_genes_of_interest(filtered_snps)
    logger.info("Looking up skin expression for %d unique genes", len(genes_of_interest))

    rna = pd.read_csv(
        rna_tissue_file,
        sep="\t",
        usecols=["Gene name", "Tissue", "nTPM"],
        dtype={"Gene name": str, "Tissue": str, "nTPM": float},
    )
    skin = rna[rna["Tissue"].str.lower() == tissue.lower()]
    skin = skin[skin["Gene name"].isin(genes_of_interest)]

    rows = []
    for _, record in skin.iterrows():
        category, score = categorize_expression(record["nTPM"])
        rows.append(
            {
                "GENE": record["Gene name"],
                "TISSUE": tissue,
                "NTPM": record["nTPM"],
                "EXPRESSION_CATEGORY": category,
                "SKIN_EXPRESSION_SCORE": score,
            }
        )

    missing = sorted(set(genes_of_interest) - {r["GENE"] for r in rows})
    if missing:
        logger.info(
            "%d genes had no skin-tissue expression record and were skipped: %s",
            len(missing),
            ", ".join(missing),
        )

    result = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    result = result.sort_values("NTPM", ascending=False).reset_index(drop=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filtered-snps", type=Path, default=config.STEP1_OUTPUT)
    parser.add_argument("--rna-tissue-file", type=Path, default=config.RNA_TISSUE_FILE)
    parser.add_argument("--output", type=Path, default=config.STEP2_OUTPUT)
    args = parser.parse_args()

    filtered_snps = pd.read_csv(args.filtered_snps, sep="\t", dtype=str)
    result = score_skin_expression(filtered_snps, rna_tissue_file=args.rna_tissue_file)

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
