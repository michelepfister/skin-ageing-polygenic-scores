"""Step 2.4b - Reactome pathway evidence.

SNP-associated genes are mapped to UniProt IDs and then matched to Reactome
pathways using the ``UniProt2Reactome_All_Levels.txt`` mapping file. This
evidence is **gene-level, not SNP-specific** (like literature evidence, the
same gene-level pathway score is reused for every SNP mapped to that gene),
and the classification is **partly keyword-based**: a gene's Reactome
pathway *names* are matched against predefined keyword categories -
glutathione metabolism, ROS detoxification, antioxidant defense, oxidative
stress (tier 3, direct), and cellular senescence, collagen/ECM biology,
inflammation, lipid metabolism, detoxification/xenobiotic metabolism, and
skin aging (tier 2, related) - see ``pipeline.config.PATHWAY_DIRECT_CATEGORIES``
/ ``PATHWAY_RELATED_CATEGORIES``. This is a transparent text-matching
heuristic, not a curated ontology mapping.

A pathway score from 0-3 is assigned, where 3 indicates direct
oxidative-stress/glutathione pathway membership, 2 related skin-aging or
detoxification pathways, 1 indirect pathway relevance, and 0 no relevant
pathway annotation.

A manually curated fallback (``pipeline.config.PATHWAY_CURATED_OVERRIDES``)
is applied for a small number of genes - currently only GSR - where the
automatic Reactome/UniProt lookup does not sufficiently capture a
well-established, direct biological role; this is an explicit manual
biological correction, not a database lookup result, and only takes effect
if the automatic score would otherwise be lower.

Output: one row per gene, written to ``results/05_pathway_evidence.tsv``.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.uniprot_mapping import map_genes_to_uniprot
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table, split_genes

logger = get_logger(__name__)

OUTPUT_COLUMNS = ["GENE", "UNIPROT_ID", "RELEVANT_REACTOME_PATHWAYS", "PATHWAY_SCORE", "PATHWAY_REASON",
                  "UNIPROT_LOOKUP_STATUS"]


def collect_genes_of_interest(filtered_snps: pd.DataFrame) -> list[str]:
    genes: dict[str, None] = {}
    for gene_field in filtered_snps["GENE(S)"].fillna(""):
        for gene in split_genes(gene_field):
            genes.setdefault(gene, None)
    return list(genes.keys())


def _matches_any_keyword(pathway_name: str, keywords: list[str]) -> bool:
    lowered = pathway_name.lower()
    return any(keyword in lowered for keyword in keywords)


def classify_pathways(pathway_names: list[str]) -> tuple[int, str, list[str]]:
    """Classify a gene's Reactome pathways into a (score, reason, relevant_pathways) tuple.

    Classification is keyword-based (see ``pipeline.config.PATHWAY_DIRECT_CATEGORIES``
    / ``PATHWAY_RELATED_CATEGORIES``): pathway *names* are matched as
    case-insensitive substrings, not looked up against a curated ontology.
    """
    if not pathway_names:
        return 0, config.PATHWAY_REASON_NO_ANNOTATION, []

    direct_hits = [p for p in pathway_names if _matches_any_keyword(p, config.PATHWAY_DIRECT_KEYWORDS)]
    if direct_hits:
        return 3, config.PATHWAY_REASON_DIRECT, direct_hits

    related_hits = [p for p in pathway_names if _matches_any_keyword(p, config.PATHWAY_RELATED_KEYWORDS)]
    if related_hits:
        return 2, config.PATHWAY_REASON_RELATED, related_hits

    return 1, config.PATHWAY_REASON_INDIRECT, []


def apply_curated_override(
    gene: str, score: int, reason: str, relevant_pathways: list[str]
) -> tuple[int, str, list[str]]:
    """Apply a manual curated fallback (``config.PATHWAY_CURATED_OVERRIDES``) for ``gene``.

    Curated overrides are an explicit, documented manual biological
    correction for genes where automatic Reactome/UniProt mapping is known
    not to sufficiently capture a well-established, direct biological role
    (currently only GSR). The override is only applied as a fallback: if the
    automatic score is already greater than or equal to the curated score,
    the automatic result is kept unchanged.
    """
    override = config.PATHWAY_CURATED_OVERRIDES.get(gene)
    if override and score < override["score"]:
        return override["score"], override["reason"], override["pathways"]
    return score, reason, relevant_pathways


def load_reactome_pathways_for_uniprot_ids(
    uniprot_ids: set[str],
    reactome_file: Path = config.REACTOME_FILE,
) -> dict[str, list[str]]:
    """Return ``uniprot_id -> [pathway_name, ...]`` restricted to human pathways."""
    pathways: dict[str, list[str]] = {}
    reactome = pd.read_csv(
        reactome_file,
        sep="\t",
        header=None,
        names=["uniprot_id", "reactome_id", "url", "pathway_name", "evidence_code", "species"],
        usecols=["uniprot_id", "pathway_name", "species"],
        dtype=str,
    )
    reactome = reactome[
        (reactome["species"] == config.REACTOME_SPECIES) & (reactome["uniprot_id"].isin(uniprot_ids))
    ]
    for uniprot_id, group in reactome.groupby("uniprot_id"):
        pathways[uniprot_id] = sorted(set(group["pathway_name"]))
    return pathways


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
        if uniprot_id:
            pathway_names = pathways_by_uniprot.get(uniprot_id, [])
            score, reason, relevant_pathways = classify_pathways(pathway_names)
        else:
            score, reason, relevant_pathways = 0, config.PATHWAY_REASON_NO_UNIPROT, []

        score, reason, relevant_pathways = apply_curated_override(gene, score, reason, relevant_pathways)
        rows.append(
            {
                "GENE": gene,
                "UNIPROT_ID": uniprot_id or "",
                "RELEVANT_REACTOME_PATHWAYS": "; ".join(relevant_pathways),
                "PATHWAY_SCORE": score,
                "PATHWAY_REASON": reason,
                "UNIPROT_LOOKUP_STATUS": statuses.get(gene, "unknown"),
            }
        )

    result = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    result = result.sort_values(["PATHWAY_SCORE", "GENE"], ascending=[False, True]).reset_index(drop=True)
    return result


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
