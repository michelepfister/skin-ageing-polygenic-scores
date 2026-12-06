"""Step 2.4b - Score gene-level Reactome pathway evidence by biological domain.

Match UniProt accessions and their isoforms to human pathways in the Reactome
All Levels export. Use curated stable pathway IDs to score every gene in every
primary domain. Report the IDs and names supporting the highest matching tier.
"""
from __future__ import annotations

import argparse
from collections.abc import Set
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.uniprot_mapping import map_genes_to_uniprot
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table, split_genes

logger = get_logger(__name__)

OUTPUT_COLUMNS = [
    "GENE", "PRIMARY_DOMAIN", "UNIPROT_ID", "RELEVANT_REACTOME_PATHWAYS",
    "RELEVANT_REACTOME_IDS", "PATHWAY_SCORE", "PATHWAY_REASON", "UNIPROT_LOOKUP_STATUS",
]


def collect_genes_of_interest(filtered_snps: pd.DataFrame) -> list[str]:
    genes: dict[str, None] = {}
    for gene_field in filtered_snps["GENE(S)"].fillna(""):
        for gene in split_genes(gene_field):
            genes.setdefault(gene, None)
    return list(genes.keys())


def classify_pathways(pathway_ids: Set[str], domain: str) -> tuple[int, str, set[str]]:
    """Return the highest tier and the pathway IDs that support it for this domain."""
    mapping = config.PATHWAY_DOMAIN_IDS[domain]
    if direct := pathway_ids & mapping["direct"]:
        return 3, config.PATHWAY_REASON_DIRECT, direct
    if related := pathway_ids & mapping["related"]:
        return 2, config.PATHWAY_REASON_RELATED, related
    if pathway_ids:
        return 1, config.PATHWAY_REASON_OTHER, set()
    return 0, config.PATHWAY_REASON_NO_ANNOTATION, set()


def load_reactome_pathways_for_uniprot_ids(
    uniprot_ids: set[str],
    reactome_file: Path = config.REACTOME_FILE,
) -> dict[str, dict[str, str]]:
    """Index human pathways by base UniProt accession and stable Reactome ID."""
    if not uniprot_ids:
        return {}
    reactome = pd.read_csv(
        reactome_file,
        sep="\t",
        header=None,
        names=["uniprot_id", "reactome_id", "url", "pathway_name", "evidence_code", "species"],
        usecols=["uniprot_id", "reactome_id", "pathway_name", "species"],
        dtype=str,
    )
    human = reactome.loc[
        reactome["species"].eq(config.REACTOME_SPECIES), ["uniprot_id", "reactome_id", "pathway_name"],
    ].dropna()
    human["uniprot_id"] = human["uniprot_id"].str.replace(r"-[0-9]+$", "", regex=True)
    matched = human.loc[human["uniprot_id"].isin(uniprot_ids)]
    return {
        accession: dict(sorted(zip(group["reactome_id"], group["pathway_name"])))
        for accession, group in matched.groupby("uniprot_id")
    }


def score_pathway_evidence(
    filtered_snps: pd.DataFrame,
    reactome_file: Path = config.REACTOME_FILE,
    use_cache: bool = True,
) -> pd.DataFrame:
    genes = collect_genes_of_interest(filtered_snps)
    logger.info("Scoring Reactome pathway evidence for %d genes", len(genes))

    statuses: dict[str, str] = {}
    gene_to_uniprot = map_genes_to_uniprot(genes, use_cache=use_cache, statuses=statuses)
    mapped_uniprot_ids = {uid for uid in gene_to_uniprot.values() if uid}
    pathways_by_uniprot = load_reactome_pathways_for_uniprot_ids(
        mapped_uniprot_ids, reactome_file=reactome_file
    )

    rows = []
    for gene in genes:
        uniprot_id = gene_to_uniprot.get(gene)
        pathways = pathways_by_uniprot.get(uniprot_id, {})
        for domain in config.BIOLOGICAL_DOMAINS:
            score, reason, relevant_ids = classify_pathways(pathways.keys(), domain)
            if not uniprot_id:
                reason = config.PATHWAY_REASON_NO_UNIPROT
            ordered_ids = sorted(relevant_ids)
            rows.append(
                {
                    "GENE": gene,
                    "PRIMARY_DOMAIN": domain,
                    "UNIPROT_ID": uniprot_id or "",
                    "RELEVANT_REACTOME_PATHWAYS": "; ".join(pathways[path_id] for path_id in ordered_ids),
                    "RELEVANT_REACTOME_IDS": "; ".join(ordered_ids),
                    "PATHWAY_SCORE": score,
                    "PATHWAY_REASON": reason,
                    "UNIPROT_LOOKUP_STATUS": statuses.get(gene, "unknown"),
                }
            )

    result = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    return result.sort_values(
        ["PRIMARY_DOMAIN", "PATHWAY_SCORE", "GENE"], ascending=[True, False, True]
    ).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filtered-snps", type=Path, default=config.STEP1_OUTPUT)
    parser.add_argument("--reactome-file", type=Path, default=config.REACTOME_FILE)
    parser.add_argument("--output", type=Path, default=config.STEP5_OUTPUT)
    parser.add_argument("--no-cache", action="store_true", help="Disable the UniProt mapping cache")
    args = parser.parse_args()

    filtered_snps = read_snp_table(args.filtered_snps)
    result = score_pathway_evidence(
        filtered_snps, reactome_file=args.reactome_file, use_cache=not args.no_cache,
    )

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
