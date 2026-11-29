"""Step 2.3 - Combined GTEx skin eQTL and deCODE pQTL evidence.

This is the ``eQTL_pQTL.py`` script referenced in the Methods section: it
reads the filtered GWAS SNP file (Step 2.1 output) and matches retained SNPs
by rsID to:

  * GTEx v10 eGene summary files for sun-exposed skin, non-sun-exposed skin,
    and cultured fibroblasts (``GTEx_eQTL/*.v10.eGenes.txt.gz``), extracted
    from the ``GTEx_Analysis_v10_eQTL.tar`` archive downloaded from the GTEx
    Portal's Adult GTEx QTL download section.
  * deCODE genetics pQTL summary statistic files, one per assayed protein
    (``pQTL/*.txt.gz``).

For each SNP it records the associated gene(s) (carried over from Step 2.1),
matched tissues/files, minimum QTL p-value, number of hits, and whether eQTL
evidence, pQTL evidence, or both were present. When a SNP has more than one
QTL match (e.g. present in more than one skin eGene file, or in more than one
deCODE protein file), the matches are summarized per SNP by the *minimum*
p-value across all matches (``EQTL_MIN_PVALUE`` / ``PQTL_MIN_PVALUE``) and
the *number of hits* (``EQTL_NUM_HITS`` / ``PQTL_NUM_HITS``); the minimum
p-value is what drives the tiered score. eQTL and pQTL support are scored
based on the strongest association p-value, with eQTL scoring additionally
considering evidence across multiple relevant tissues.

Output: one row per filtered SNP association, written to
``results/03_eqtl_pqtl_evidence.tsv``.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config
from pipeline.utils import ensure_parent_dir, get_logger, read_snp_table

logger = get_logger(__name__)

OUTPUT_COLUMNS = [
    "SNP",
    "GENE(S)",
    "DOMAIN_TAGS",
    "PRIMARY_DOMAIN",
    "GWAS_P_VALUE",
    "EQTL",
    "EQTL_MATCHED_TISSUES",
    "EQTL_MIN_PVALUE",
    "EQTL_NUM_HITS",
    "EQTL_SCORE",
    "EQTL_REASON",
    "EQTL_SOURCE_STATUS",
    "EQTL_MULTI_TISSUE_METHOD",
    "PQTL",
    "PQTL_MATCHED_FILES",
    "PQTL_MIN_PVALUE",
    "PQTL_NUM_HITS",
    "PQTL_SCORE",
    "PQTL_REASON",
    "PQTL_SOURCE_STATUS",
]


def _qtl_tier(pvalue: float) -> tuple[int, str]:
    """Return (score, label) for a QTL p-value using config.QTL_PVALUE_TIERS."""
    for upper_bound, score, label in config.QTL_PVALUE_TIERS:
        if pvalue < upper_bound:
            return score, label
    raise AssertionError("QTL_PVALUE_TIERS must end with an unbounded (inf) tier")


def _protein_label_from_filename(path: Path) -> str:
    """Turn ``4911_49_GSTP1_Glutathione_S_transferase_Pi.txt.gz`` into a readable label."""
    stem = path.name
    for suffix in (".txt.gz", ".gz", ".txt"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    parts = stem.split("_")
    if len(parts) >= 3:
        gene = parts[2]
        protein_name = " ".join(parts[3:]) if len(parts) > 3 else gene
        return f"{gene}:{protein_name}"
    return stem


def collect_target_rsids(filtered_snps: pd.DataFrame) -> set[str]:
    return set(filtered_snps["SNP"].dropna().unique())


def match_eqtl_evidence(
    target_rsids: set[str],
    gtex_eqtl_dir: Path = config.GTEX_EQTL_DIR,
) -> dict[str, dict]:
    """Match target rsIDs against GTEx v10 eGene summary files.

    Returns a mapping ``rsid -> {"tissues": [...], "genes": [...], "min_pvalue": float, "num_hits": int}``.
    """
    evidence: dict[str, dict] = {}

    for tissue_label, filename in config.GTEX_EQTL_EGENE_FILES.items():
        file_path = gtex_eqtl_dir / filename
        if not file_path.exists():
            logger.warning("GTEx eGenes file not found, skipping: %s", file_path)
            continue

        egenes = pd.read_csv(
            file_path,
            sep="\t",
            usecols=["gene_name", "rs_id_dbSNP155_GRCh38p13", "pval_nominal"],
            dtype={"gene_name": str, "rs_id_dbSNP155_GRCh38p13": str, "pval_nominal": float},
        )
        hits = egenes[egenes["rs_id_dbSNP155_GRCh38p13"].isin(target_rsids)]
        for _, record in hits.iterrows():
            rsid = record["rs_id_dbSNP155_GRCh38p13"]
            entry = evidence.setdefault(rsid, {"tissues": [], "genes": [], "min_pvalue": None, "num_hits": 0})
            entry["tissues"].append(tissue_label)
            entry["genes"].append(record["gene_name"])
            entry["num_hits"] += 1
            pval = record["pval_nominal"]
            if 0 <= pval < config.EQTL_MULTI_TISSUE_PVALUE:
                entry.setdefault("significant_tissues", set()).add(tissue_label)
            if entry["min_pvalue"] is None or pval < entry["min_pvalue"]:
                entry["min_pvalue"] = pval

        logger.info("eQTL: %s -> %d matches", tissue_label, len(hits))

    return evidence


def match_pqtl_evidence(
    target_rsids: set[str],
    pqtl_dir: Path = config.PQTL_DIR,
    chunksize: int = 2_000_000,
) -> dict[str, dict]:
    """Match target rsIDs against deCODE pQTL summary statistic files.

    Returns a mapping ``rsid -> {"files": [...], "min_pvalue": float, "num_hits": int}``.
    """
    evidence: dict[str, dict] = {}
    pqtl_files = sorted(pqtl_dir.glob("*.txt.gz"))
    if not pqtl_files:
        logger.warning("No pQTL files found in %s", pqtl_dir)

    for file_path in pqtl_files:
        label = _protein_label_from_filename(file_path)
        file_hits = 0
        for chunk in pd.read_csv(
            file_path,
            sep="\t",
            usecols=["rsids", "Pval"],
            dtype={"rsids": str, "Pval": float},
            chunksize=chunksize,
        ):
            hits = chunk[chunk["rsids"].isin(target_rsids)]
            if hits.empty:
                continue
            file_hits += len(hits)
            for _, record in hits.iterrows():
                rsid = record["rsids"]
                entry = evidence.setdefault(rsid, {"files": [], "min_pvalue": None, "num_hits": 0})
                entry["files"].append(label)
                entry["num_hits"] += 1
                pval = record["Pval"]
                if entry["min_pvalue"] is None or pval < entry["min_pvalue"]:
                    entry["min_pvalue"] = pval

        logger.info("pQTL: %s -> %d matches", label, file_hits)

    return evidence


def build_eqtl_pqtl_table(
    filtered_snps: pd.DataFrame,
    gtex_eqtl_dir: Path = config.GTEX_EQTL_DIR,
    pqtl_dir: Path = config.PQTL_DIR,
) -> pd.DataFrame:
    target_rsids = collect_target_rsids(filtered_snps)
    logger.info("Matching %d unique SNPs against eQTL/pQTL databases", len(target_rsids))

    missing = [filename for filename in config.GTEX_EQTL_EGENE_FILES.values()
               if not (gtex_eqtl_dir / filename).is_file()]
    eqtl_status = "missing files: " + "; ".join(missing) if missing else "all configured files scanned"
    pqtl_files = sorted(path.name for path in pqtl_dir.glob("*.txt.gz") if path.is_file())
    pqtl_status = "scanned available files: " + "; ".join(pqtl_files) if pqtl_files else "no source files"
    logger.info("QTL source coverage: GTEx %s; pQTL %s", eqtl_status, pqtl_status)
    eqtl_evidence = match_eqtl_evidence(target_rsids, gtex_eqtl_dir=gtex_eqtl_dir)
    pqtl_evidence = match_pqtl_evidence(target_rsids, pqtl_dir=pqtl_dir)

    rows = []
    for _, record in filtered_snps.iterrows():
        rsid = record["SNP"]
        eqtl = eqtl_evidence.get(rsid)
        pqtl = pqtl_evidence.get(rsid)

        if eqtl:
            eqtl_score, eqtl_label = _qtl_tier(eqtl["min_pvalue"])
            multi_tissue = len(eqtl.get("significant_tissues", set())) >= config.EQTL_MULTI_TISSUE_MIN_COUNT
            if multi_tissue:
                eqtl_score += config.EQTL_MULTI_TISSUE_BONUS
            eqtl_score = min(eqtl_score, config.MAX_QTL_SCORE)
            eqtl_flag = "Yes"
            eqtl_matched_tissues = "; ".join(eqtl["tissues"])
            eqtl_min_pvalue = eqtl["min_pvalue"]
            eqtl_num_hits = eqtl["num_hits"]
            eqtl_reason = f"{eqtl_label} eQTL evidence" + (
                " across multiple tissues" if multi_tissue else ""
            )
        else:
            eqtl_score, eqtl_flag = 0, "No"
            eqtl_matched_tissues, eqtl_min_pvalue, eqtl_num_hits = "", "", 0
            eqtl_reason = "No matching eQTL found in available GTEx skin eGene files"

        if pqtl:
            pqtl_score, pqtl_label = _qtl_tier(pqtl["min_pvalue"])
            pqtl_flag = "Yes"
            pqtl_matched_files = "; ".join(pqtl["files"])
            pqtl_min_pvalue = pqtl["min_pvalue"]
            pqtl_num_hits = pqtl["num_hits"]
            pqtl_reason = f"{pqtl_label} pQTL evidence"
        else:
            pqtl_score, pqtl_flag = 0, "No"
            pqtl_matched_files, pqtl_min_pvalue, pqtl_num_hits = "", "", 0
            pqtl_reason = config.PQTL_NO_MATCH_REASON

        rows.append(
            {
                **record.to_dict(),
                "SNP": rsid,
                "GENE(S)": record["GENE(S)"],
                "DOMAIN_TAGS": record.get("DOMAIN_TAGS", config.DEFAULT_DOMAIN_NAME),
                "PRIMARY_DOMAIN": record.get("PRIMARY_DOMAIN", config.DEFAULT_DOMAIN_NAME),
                "GWAS_P_VALUE": record["GWAS_P_VALUE"],
                "EQTL": eqtl_flag,
                "EQTL_MATCHED_TISSUES": eqtl_matched_tissues,
                "EQTL_MIN_PVALUE": eqtl_min_pvalue,
                "EQTL_NUM_HITS": eqtl_num_hits,
                "EQTL_SCORE": eqtl_score,
                "EQTL_REASON": eqtl_reason,
                "EQTL_SOURCE_STATUS": eqtl_status,
                "EQTL_MULTI_TISSUE_METHOD": config.EQTL_MULTI_TISSUE_METHOD,
                "PQTL": pqtl_flag,
                "PQTL_MATCHED_FILES": pqtl_matched_files,
                "PQTL_MIN_PVALUE": pqtl_min_pvalue,
                "PQTL_NUM_HITS": pqtl_num_hits,
                "PQTL_SCORE": pqtl_score,
                "PQTL_REASON": pqtl_reason,
                "PQTL_SOURCE_STATUS": pqtl_status,
            }
        )

    return pd.DataFrame(rows, columns=list(dict.fromkeys([*filtered_snps.columns, *OUTPUT_COLUMNS])))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filtered-snps", type=Path, default=config.STEP1_OUTPUT)
    parser.add_argument("--gtex-eqtl-dir", type=Path, default=config.GTEX_EQTL_DIR)
    parser.add_argument("--pqtl-dir", type=Path, default=config.PQTL_DIR)
    parser.add_argument("--output", type=Path, default=config.STEP3_OUTPUT)
    args = parser.parse_args()

    filtered_snps = read_snp_table(args.filtered_snps)
    result = build_eqtl_pqtl_table(
        filtered_snps, gtex_eqtl_dir=args.gtex_eqtl_dir, pqtl_dir=args.pqtl_dir
    )

    ensure_parent_dir(args.output)
    result.to_csv(args.output, sep="\t", index=False)
    logger.info("Wrote %d rows to %s", len(result), args.output)


if __name__ == "__main__":
    main()
