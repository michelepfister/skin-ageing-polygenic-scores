"""Step 2.3 - Combined GTEx skin eQTL and deCODE pQTL evidence.

This is the ``eQTL_pQTL.py`` script referenced in the Methods section: it
reads the filtered GWAS SNP file (Step 2.1 output) and matches retained SNPs
to:

  * GTEx v10 significant variant-gene pair files for sun-exposed skin,
    non-sun-exposed skin and cultured fibroblasts
    (``GTEx_eQTL/*.v10.eQTLs.signif_pairs.parquet``), extracted from the
    ``GTEx_Analysis_v10_eQTL.tar`` archive downloaded from the GTEx Portal's
    Adult GTEx QTL download section. These files list every variant-gene pair
    that passes GTEx's per-gene significance threshold. GTEx identifies
    variants as ``chr_pos_ref_alt_b38``, so SNPs are matched on their GRCh38
    position from the GWAS Catalog. GTEx anchors indels at the preceding base,
    one position before the GWAS Catalog coordinate, so indels are shifted by
    one before matching. When the GWAS risk allele is known it must be the GTEx
    reference or alternative allele on either strand. The eGenes summary files are
    read only to translate GTEx gene IDs into gene symbols.
  * deCODE genetics pQTL summary statistic files, one per assayed protein
    (``pQTL/*.txt.gz``), matched by rsID. A deCODE row may list several
    rsIDs separated by commas; each of them is matched.

For each SNP it records the associated gene(s) (carried over from Step 2.1),
matched tissues/files, the eQTL target genes, minimum QTL p-value, number of
hits, and whether eQTL evidence, pQTL evidence, or both were present. When a
SNP has more than one QTL match, the matches are summarized per SNP by the
*minimum* p-value across all matches (``EQTL_MIN_PVALUE`` /
``PQTL_MIN_PVALUE``) and the *number of hits* (``EQTL_NUM_HITS`` /
``PQTL_NUM_HITS``); the minimum p-value drives the tiered score.

eQTL scoring additionally adds a bonus when the SNP is a significant eQTL in
at least two of the three tissues. Because deCODE files contain summary
statistics for every variant, pQTL support requires genome-wide significance
(``config.PQTL_SIGNIFICANCE_PVALUE``, p < 5e-8); weaker matches are reported
but score 0.

Output: one row per filtered SNP association, written to
``results/03_eqtl_pqtl_evidence.tsv``.
"""
from __future__ import annotations

import argparse
import re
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
    "EQTL_GENES",
    "EQTL_MIN_PVALUE",
    "EQTL_NUM_HITS",
    "EQTL_SCORE",
    "EQTL_REASON",
    "EQTL_SOURCE_STATUS",
    "EQTL_MULTI_TISSUE_METHOD",
    "PQTL",
    "PQTL_MATCHED_FILES",
    "PQTL_SIGNIFICANT_FILES",
    "PQTL_MIN_PVALUE",
    "PQTL_NUM_HITS",
    "PQTL_SCORE",
    "PQTL_REASON",
    "PQTL_SOURCE_STATUS",
]

EQTL_NO_MATCH_REASON = "No significant eQTL found in available GTEx skin/fibroblast files"
EQTL_NO_POSITION_REASON = "No GRCh38 position available for eQTL matching"

_CHROMOSOME = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT?)$", re.IGNORECASE)
_ALLELE = re.compile(r"^[ACGT]+$")
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _allele_matches(allele: str | None, ref: str, alt: str) -> bool:
    """True when the risk allele is unknown or is GTEx's ref/alt allele on either strand.

    The GWAS Catalog reports risk alleles on the strand used by each study, so
    a reverse-complemented allele still identifies the same variant.
    """
    if allele is None:
        return True
    flipped = allele.translate(_COMPLEMENT)[::-1]
    return bool({allele, flipped} & {ref, alt})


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


def _snp_locus(record: pd.Series) -> tuple[str, str | None] | None:
    """Return the GTEx-style ``chrN_pos`` key and known risk allele, or None without a position."""
    chromosome = _CHROMOSOME.match(str(record.get("CHR_ID", "")).strip())
    position = str(record.get("CHR_POS", "")).strip()
    if not chromosome or not position.isdigit():
        return None
    name = chromosome.group(1).upper()
    name = "M" if name in {"M", "MT"} else name
    risk = str(record.get("STRONGEST_SNP_RISK_ALLELE", "")).rsplit("-", 1)[-1].strip().upper()
    return f"chr{name}_{position}", risk if _ALLELE.match(risk) else None


def collect_target_loci(filtered_snps: pd.DataFrame) -> dict[str, tuple[str, str | None]]:
    """Map each SNP with a usable GRCh38 position to its GTEx key and known risk allele."""
    loci = {}
    for _, record in filtered_snps.iterrows():
        locus = _snp_locus(record)
        if locus is not None:
            loci[record["SNP"]] = locus
    return loci


def _gtex_gene_names(gtex_eqtl_dir: Path) -> dict[str, str]:
    names: dict[str, str] = {}
    for filename in config.GTEX_EQTL_EGENE_FILES.values():
        path = gtex_eqtl_dir / filename
        if not path.is_file():
            logger.warning("GTEx eGenes file not found; gene IDs are reported without symbols: %s", path)
            continue
        genes = pd.read_csv(path, sep="\t", usecols=["gene_id", "gene_name"], dtype=str)
        names.update(zip(genes["gene_id"], genes["gene_name"]))
    return names


def match_eqtl_evidence(
    target_loci: dict[str, tuple[str, str | None]],
    gtex_eqtl_dir: Path = config.GTEX_EQTL_DIR,
) -> dict[str, dict]:
    """Match target SNP positions against GTEx v10 significant variant-gene pair files.

    Returns a mapping
    ``rsid -> {"tissues": [...], "genes": [...], "min_pvalue": float, "num_hits": int}``,
    where ``num_hits`` counts significant variant-gene pairs across tissues.
    """
    snps_by_key: dict[str, list[tuple[str, str | None]]] = {}
    for rsid, (key, allele) in target_loci.items():
        snps_by_key.setdefault(key, []).append((rsid, allele))
    gene_names = _gtex_gene_names(gtex_eqtl_dir)
    evidence: dict[str, dict] = {}

    for tissue_label, filename in config.GTEX_EQTL_SIGNIF_PAIR_FILES.items():
        file_path = gtex_eqtl_dir / filename
        if not file_path.is_file():
            logger.warning("GTEx significant-pairs file not found, skipping: %s", file_path)
            continue

        pairs = pd.read_parquet(file_path, columns=["variant_id", "gene_id", "pval_nominal"])
        parts = pairs["variant_id"].str.split("_", expand=True)
        # GTEx (VCF) places an indel at the base before the event, whereas the
        # GWAS Catalog reports the first inserted/deleted base: shift indels by one.
        indel = parts[2].str.len() != parts[3].str.len()
        position = pd.to_numeric(parts[1], errors="coerce").astype("Int64") + indel.astype(int)
        keys = parts[0] + "_" + position.astype(str)
        in_targets = keys.isin(snps_by_key)
        hits = pairs.loc[in_targets].assign(key=keys[in_targets], ref=parts.loc[in_targets, 2],
                                            alt=parts.loc[in_targets, 3])
        matched = 0
        for record in hits.itertuples(index=False):
            for rsid, allele in snps_by_key[record.key]:
                if not _allele_matches(allele, record.ref, record.alt):
                    continue
                entry = evidence.setdefault(
                    rsid, {"tissues": [], "genes": [], "min_pvalue": None, "num_hits": 0}
                )
                if tissue_label not in entry["tissues"]:
                    entry["tissues"].append(tissue_label)
                gene = gene_names.get(record.gene_id, record.gene_id)
                if gene not in entry["genes"]:
                    entry["genes"].append(gene)
                entry["num_hits"] += 1
                if entry["min_pvalue"] is None or record.pval_nominal < entry["min_pvalue"]:
                    entry["min_pvalue"] = record.pval_nominal
                matched += 1

        logger.info("eQTL: %s -> %d significant variant-gene pairs", tissue_label, matched)

    return evidence


def _rsid_matches(chunk: pd.DataFrame, target_rsids: set[str]) -> pd.DataFrame:
    """Rows whose rsID, or one of whose comma-separated rsIDs, is a target."""
    single = chunk[chunk["rsids"].isin(target_rsids)]
    multi = chunk[chunk["rsids"].str.contains(",", regex=False, na=False)]
    if multi.empty:
        return single
    multi = multi.assign(rsids=multi["rsids"].str.split(",")).explode("rsids")
    multi = multi.assign(rsids=multi["rsids"].str.strip())
    return pd.concat([single, multi[multi["rsids"].isin(target_rsids)]])


def match_pqtl_evidence(
    target_rsids: set[str],
    pqtl_dir: Path = config.PQTL_DIR,
    chunksize: int = 2_000_000,
) -> dict[str, dict]:
    """Match target rsIDs against deCODE pQTL summary statistic files.

    Returns a mapping ``rsid -> {"files": [...], "significant_files": [...],
    "min_pvalue": float, "num_hits": int}``; ``significant_files`` lists the
    proteins with p < ``config.PQTL_SIGNIFICANCE_PVALUE``.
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
            hits = _rsid_matches(chunk, target_rsids)
            if hits.empty:
                continue
            file_hits += len(hits)
            for rsid, pval in zip(hits["rsids"], hits["Pval"]):
                entry = evidence.setdefault(
                    rsid, {"files": [], "significant_files": [], "min_pvalue": None, "num_hits": 0}
                )
                if label not in entry["files"]:
                    entry["files"].append(label)
                if pval < config.PQTL_SIGNIFICANCE_PVALUE and label not in entry["significant_files"]:
                    entry["significant_files"].append(label)
                entry["num_hits"] += 1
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
    target_loci = collect_target_loci(filtered_snps)
    logger.info("Matching %d unique SNPs against eQTL/pQTL databases (%d with GRCh38 positions)",
                len(target_rsids), len(target_loci))

    missing = [filename for filename in config.GTEX_EQTL_SIGNIF_PAIR_FILES.values()
               if not (gtex_eqtl_dir / filename).is_file()]
    eqtl_status = "missing files: " + "; ".join(missing) if missing else "all configured files scanned"
    pqtl_files = sorted(path.name for path in pqtl_dir.glob("*.txt.gz") if path.is_file())
    pqtl_status = "scanned available files: " + "; ".join(pqtl_files) if pqtl_files else "no source files"
    logger.info("QTL source coverage: GTEx %s; pQTL %s", eqtl_status, pqtl_status)
    eqtl_evidence = match_eqtl_evidence(target_loci, gtex_eqtl_dir=gtex_eqtl_dir)
    pqtl_evidence = match_pqtl_evidence(target_rsids, pqtl_dir=pqtl_dir)

    rows = []
    for _, record in filtered_snps.iterrows():
        rsid = record["SNP"]
        eqtl = eqtl_evidence.get(rsid)
        pqtl = pqtl_evidence.get(rsid)

        if eqtl:
            eqtl_score, eqtl_label = _qtl_tier(eqtl["min_pvalue"])
            multi_tissue = len(eqtl["tissues"]) >= config.EQTL_MULTI_TISSUE_MIN_COUNT
            if multi_tissue:
                eqtl_score += config.EQTL_MULTI_TISSUE_BONUS
            eqtl_score = min(eqtl_score, config.MAX_QTL_SCORE)
            eqtl_flag = "Yes"
            eqtl_matched_tissues = "; ".join(eqtl["tissues"])
            eqtl_genes = "; ".join(eqtl["genes"])
            eqtl_min_pvalue = eqtl["min_pvalue"]
            eqtl_num_hits = eqtl["num_hits"]
            eqtl_reason = f"{eqtl_label} eQTL evidence" + (
                " across multiple tissues" if multi_tissue else ""
            )
        else:
            eqtl_score, eqtl_flag = 0, "No"
            eqtl_matched_tissues, eqtl_genes, eqtl_min_pvalue, eqtl_num_hits = "", "", "", 0
            eqtl_reason = EQTL_NO_MATCH_REASON if rsid in target_loci else EQTL_NO_POSITION_REASON

        pqtl_matched_files, pqtl_significant_files, pqtl_min_pvalue, pqtl_num_hits = "", "", "", 0
        pqtl_score, pqtl_flag, pqtl_reason = 0, "No", config.PQTL_NO_MATCH_REASON
        if pqtl:
            pqtl_matched_files = "; ".join(pqtl["files"])
            pqtl_significant_files = "; ".join(pqtl["significant_files"])
            pqtl_min_pvalue = pqtl["min_pvalue"]
            pqtl_num_hits = pqtl["num_hits"]
            if pqtl["min_pvalue"] < config.PQTL_SIGNIFICANCE_PVALUE:
                pqtl_score, pqtl_label = _qtl_tier(pqtl["min_pvalue"])
                pqtl_flag, pqtl_reason = "Yes", f"{pqtl_label} pQTL evidence"
            else:
                pqtl_reason = config.PQTL_NOT_SIGNIFICANT_REASON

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
                "EQTL_GENES": eqtl_genes,
                "EQTL_MIN_PVALUE": eqtl_min_pvalue,
                "EQTL_NUM_HITS": eqtl_num_hits,
                "EQTL_SCORE": eqtl_score,
                "EQTL_REASON": eqtl_reason,
                "EQTL_SOURCE_STATUS": eqtl_status,
                "EQTL_MULTI_TISSUE_METHOD": config.EQTL_MULTI_TISSUE_METHOD,
                "PQTL": pqtl_flag,
                "PQTL_MATCHED_FILES": pqtl_matched_files,
                "PQTL_SIGNIFICANT_FILES": pqtl_significant_files,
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
