"""Central configuration for the multi-domain SNP prioritization pipeline.

This module implements the parameters described in the Methods section of the
report "An Integrative Evidence-Based Framework for Prioritizing
Oxidative-Stress-Related SNPs in Skin Health". All gene lists, keyword lists,
scoring thresholds and weights are defined here so that the whole scoring
logic can be inspected and adjusted from a single place.

Paths default to the ``data/`` directory at the repository root, which is
where all raw input files are expected to live after cloning the repository:

    data/gwas-catalog-download-associations-v1.0-full.tsv
    data/rna_tissue_gtex.tsv
    data/GTEx_eQTL/
    data/pQTL/
    data/Reactome/UniProt2Reactome_All_Levels.txt

All paths can be overridden with environment variables, which is useful for
tests (small fixture files) and for running the pipeline against data stored
outside the repository (the raw databases are far too large to commit to
GitHub).
"""
from __future__ import annotations

import os
from pathlib import Path

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = Path(os.environ.get("GWAS_PIPELINE_DATA_DIR", REPO_ROOT / "data"))
RESULTS_DIR = Path(os.environ.get("GWAS_PIPELINE_RESULTS_DIR", REPO_ROOT / "results"))
CACHE_DIR = Path(os.environ.get("GWAS_PIPELINE_CACHE_DIR", REPO_ROOT / ".cache"))

GWAS_CATALOG_FILE = Path(
    os.environ.get(
        "GWAS_PIPELINE_GWAS_CATALOG_FILE",
        DATA_DIR / "gwas-catalog-download-associations-v1.0-full.tsv",
    )
)
RNA_TISSUE_FILE = Path(
    os.environ.get("GWAS_PIPELINE_RNA_TISSUE_FILE", DATA_DIR / "rna_tissue_gtex.tsv")
)
GTEX_EQTL_DIR = Path(os.environ.get("GWAS_PIPELINE_GTEX_EQTL_DIR", DATA_DIR / "GTEx_eQTL"))
PQTL_DIR = Path(os.environ.get("GWAS_PIPELINE_PQTL_DIR", DATA_DIR / "pQTL"))
REACTOME_FILE = Path(
    os.environ.get(
        "GWAS_PIPELINE_REACTOME_FILE",
        DATA_DIR / "Reactome" / "UniProt2Reactome_All_Levels.txt",
    )
)

# GTEx v10 significant variant-gene pair files used for skin eQTL evidence
# (2.3). They contain every variant-gene pair below GTEx's per-gene
# significance threshold, not only each gene's lead variant. Variants are
# identified as ``chr_pos_ref_alt_b38``, so SNPs are matched on their GRCh38
# position and alleles (GTEx indels sit one base before the GWAS coordinate).
GTEX_EQTL_SIGNIF_PAIR_FILES = {
    "Sun-exposed skin (lower leg)": "Skin_Sun_Exposed_Lower_leg.v10.eQTLs.signif_pairs.parquet",
    "Non-sun-exposed skin (suprapubic)": "Skin_Not_Sun_Exposed_Suprapubic.v10.eQTLs.signif_pairs.parquet",
    "Cultured fibroblasts": "Cells_Cultured_fibroblasts.v10.eQTLs.signif_pairs.parquet",
}
# The matching eGenes summary files, used only to translate GTEx gene IDs
# into gene symbols for the reported eQTL target genes.
GTEX_EQTL_EGENE_FILES = {
    "Sun-exposed skin (lower leg)": "Skin_Sun_Exposed_Lower_leg.v10.eGenes.txt.gz",
    "Non-sun-exposed skin (suprapubic)": "Skin_Not_Sun_Exposed_Suprapubic.v10.eGenes.txt.gz",
    "Cultured fibroblasts": "Cells_Cultured_fibroblasts.v10.eGenes.txt.gz",
}

# Output files, one per Methods step, mirroring the structure of the report's
# supplement tables.
STEP1_OUTPUT = RESULTS_DIR / "01_filtered_gwas_snps.tsv"
STEP1_ASSOCIATIONS = Path(os.environ.get("GWAS_PIPELINE_STEP1_ASSOCIATIONS",
                                        RESULTS_DIR / "01_gwas_associations.tsv"))
# Haplotype and SNP x SNP interaction records: supplementary only, never used
# for SNP selection, p-value ranking or effect sizes.
STEP1_MULTI_SNP_ASSOCIATIONS = Path(os.environ.get("GWAS_PIPELINE_STEP1_MULTI_SNP_ASSOCIATIONS",
                                                  RESULTS_DIR / "01_multi_snp_associations.tsv"))
STEP2_OUTPUT = RESULTS_DIR / "02_skin_expression_scores.tsv"
STEP3_OUTPUT = RESULTS_DIR / "03_eqtl_pqtl_evidence.tsv"
STEP4_OUTPUT = RESULTS_DIR / "04_literature_evidence.tsv"
STEP5_OUTPUT = RESULTS_DIR / "05_pathway_evidence.tsv"
STEP6_OUTPUT = RESULTS_DIR / "06_snp_priority_score.tsv"
STEP7_OUTPUT = RESULTS_DIR / "07_domain_normalized_ranked_snps.tsv"

STEP8_OUTPUT = Path(os.environ.get(
    "GWAS_PIPELINE_STEP8_OUTPUT", RESULTS_DIR / "08_domain_ld_clumped_snps.tsv",
))
STEP8_REPORT = Path(os.environ.get("GWAS_PIPELINE_STEP8_REPORT",
                                  RESULTS_DIR / "08_domain_ld_clumped_snps_report.txt"))
STEP9_OUTPUT = Path(os.environ.get(
    "GWAS_PIPELINE_STEP9_OUTPUT", RESULTS_DIR / "09_final_candidate_panel.tsv",
))
STEP9_AUDIT = Path(os.environ.get("GWAS_PIPELINE_STEP9_AUDIT",
                                 RESULTS_DIR / "09_final_candidate_panel_audit.tsv"))
STEP9_REPORT = Path(os.environ.get("GWAS_PIPELINE_STEP9_REPORT",
                                  RESULTS_DIR / "09_final_candidate_panel_report.txt"))

PLINK2_EXECUTABLE = os.environ.get("GWAS_PIPELINE_PLINK2", os.environ.get("PLINK2", "plink2"))
LD_REFERENCE_PREFIX = Path(os.environ.get(
    "GWAS_PIPELINE_LD_REFERENCE_PREFIX",
    REPO_ROOT / "European GRCh38 reference panel" / "output" / "1000G_EUR_hg38",
))
LD_REFERENCE_BUILD = os.environ.get("GWAS_PIPELINE_LD_REFERENCE_BUILD", "GRCh38/hg38")
LD_R2_THRESHOLD = float(os.environ.get("GWAS_PIPELINE_LD_R2_THRESHOLD", "0.2"))
LD_WINDOW_KB = float(os.environ.get("GWAS_PIPELINE_LD_WINDOW_KB", "500"))
LD_INTERMEDIATE_DIR = Path(os.environ.get("GWAS_PIPELINE_LD_INTERMEDIATE_DIR",
                                         RESULTS_DIR / "intermediate" / "step08_ld"))

UNIPROT_CACHE_FILE = CACHE_DIR / "gene_to_uniprot.json"
PUBMED_CACHE_FILE = CACHE_DIR / "pubmed_hit_counts.json"

# ---------------------------------------------------------------------------
# Step 2.1 - Filter GWAS Catalog for skin-aging / longevity domains
# ---------------------------------------------------------------------------
# Oxidative stress is one of eight peer domains in the default longevity
# model. Gene lists can be broad because every domain also requires a matching
# trait keyword; gene-only associations are never retained.
SKIN_AGING_CONTEXT_KEYWORDS = [
    "skin aging", "skin ageing", "cutaneous aging", "cutaneous ageing",
    "photoaging", "photoageing", "skin longevity",
]

OXIDATIVE_STRESS_GENES = [
    # Glutathione S-transferases (utilization / conjugation)
    "GSTA1", "GSTA2", "GSTA3", "GSTA4", "GSTA5",
    "GSTM1", "GSTM2", "GSTM3", "GSTM4", "GSTM5",
    "GSTO1", "GSTO2", "GSTP1", "GSTT1", "GSTT2", "GSTT2B",
    "GSTZ1", "GSTK1", "MGST1", "MGST2", "MGST3",
    "GSS", "GSR", "SOD1", "SOD2", "SOD3", "CAT", "NFE2L2", "KEAP1",
    "GPX1", "GPX2", "GPX3", "GPX4", "PRDX1", "PRDX2", "PRDX3",
    "PRDX4", "PRDX5", "PRDX6", "TXN", "TXNRD1", "NOX1", "NOX4", "APOE",
]

# Keywords are matched case-insensitively against the DISEASE/TRAIT column as
# whole words or phrases (see ``filter_gwas_catalog._compile_keyword_pattern``):
# a keyword never matches inside a longer word, spaces and hyphens are
# interchangeable, and a regular plural ending (-s/-es) is accepted. Compound
# names that should match are therefore listed explicitly. These terms cover
# glutathione as well as broader redox homeostasis.
OXIDATIVE_STRESS_KEYWORDS = [
    "oxidative stress",
    "glutathione",
    "reactive oxygen species",
    "redox", "antioxidant", "superoxide", "lipid peroxidation",
    # Redox enzyme families named as compounds in protein-level traits:
    # thioredoxins (TXN family) and peroxiredoxins (PRDX1-6).
    "thioredoxin", "peroxiredoxin",
    # Glyoxalase II (HAGH), a glutathione-dependent detoxification enzyme.
    "hydroxyacylglutathione hydrolase",
] + SKIN_AGING_CONTEXT_KEYWORDS

GENOMIC_STABILITY_GENES = [
    "XPA", "XPC", "DDB1", "DDB2", "ERCC1", "ERCC2", "ERCC3", "ERCC4",
    "ERCC5", "POLH", "OGG1", "MUTYH", "APEX1", "XRCC1", "ATM", "ATR",
    "BRCA1", "BRCA2", "RAD51", "TP53", "TERT", "TERC", "POT1", "RTEL1",
]
GENOMIC_STABILITY_KEYWORDS = [
    "dna damage", "dna repair", "nucleotide excision repair",
    "base excision repair", "double-strand break", "genome maintenance",
    "genomic instability", "uv-induced dna", "telomere", "telomere length",
] + SKIN_AGING_CONTEXT_KEYWORDS

MITOCHONDRIAL_FUNCTION_GENES = [
    "PPARGC1A", "TFAM", "PINK1", "PRKN", "BNIP3", "BNIP3L", "MFN1", "MFN2",
    "OPA1", "DNM1L", "SIRT3", "POLG", "TWNK", "NDUFS1", "NDUFV1", "SDHA",
    "UQCRC1", "COX4I1", "ATP5F1A", "PRKAA1", "PRKAA2",
]
MITOCHONDRIAL_FUNCTION_KEYWORDS = [
    "mitochondrial dysfunction", "mitochondrial function", "mitophagy",
    "mitochondrial biogenesis", "electron transport", "respiratory chain",
    "mitochondrial dna", "mtdna", "energy metabolism", "cellular energetics",
] + SKIN_AGING_CONTEXT_KEYWORDS

CELLULAR_SENESCENCE_GENES = [
    "CDKN2A", "CDKN1A", "TP53", "RB1", "LMNB1", "GLB1", "SERPINE1",
    "FOXO3", "SIRT1", "SIRT6", "MTOR", "IL6", "CXCL8", "BCL2", "BCL2L1",
]
CELLULAR_SENESCENCE_KEYWORDS = [
    "cellular senescence", "senescence", "senescent", "cell-cycle arrest",
    "cell cycle arrest", "senescence-associated secretory phenotype", "sasp",
    "senolytic", "senescence clearance", "p16", "p21",
] + SKIN_AGING_CONTEXT_KEYWORDS

INFLAMMATION_GENES = [
    "IL1A", "IL1B", "IL6", "IL10", "TNF", "NFKB1", "RELA",
    "CXCL8", "CRP", "TLR2", "TLR4", "MYD88", "NLRP3", "CASP1", "STAT3",
]
INFLAMMATION_KEYWORDS = [
    "inflammation", "inflammatory", "inflammaging", "immune aging",
    "immune ageing", "cytokine", "interleukin", "innate immune", "nf-kappa",
    "nf-kb", "tumor necrosis factor", "sasp",
] + SKIN_AGING_CONTEXT_KEYWORDS

BARRIER_EPIDERMAL_MAINTENANCE_GENES = [
    "FLG", "FLG2", "LOR", "IVL", "KRT1", "KRT10", "KRT14", "KRT5",
    "DSG1", "DSP", "CLDN1", "TGM1", "ABCA12", "ALOX12B", "CERS3",
    "ELOVL1", "ELOVL4", "KLF4", "GRHL3", "TP63",
]
BARRIER_EPIDERMAL_MAINTENANCE_KEYWORDS = [
    "skin barrier", "epidermal barrier", "barrier function", "epidermal homeostasis",
    "keratinocyte differentiation", "epidermal differentiation", "filaggrin",
    "lipid barrier", "skin regeneration", "epidermal regeneration",
] + SKIN_AGING_CONTEXT_KEYWORDS

EXTRACELLULAR_MATRIX_GENES = [
    "COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL7A1", "ELN", "FBN1",
    "MMP1", "MMP2", "MMP3", "MMP9", "MMP12", "MMP14", "TIMP1", "TIMP2",
    "LOX", "TGFB1", "TGFBR1", "TGFBR2", "FN1", "HAS2",
]
EXTRACELLULAR_MATRIX_KEYWORDS = [
    "extracellular matrix", "matrix remodeling", "matrix remodelling", "collagen",
    # Collagen-degrading (MMP-1, MMP-2) and collagen-processing enzymes and
    # precursors; whole-word matching no longer finds them through "collagen".
    "collagenase", "procollagen",
    "elastin", "skin elasticity", "skin wrinkling", "wrinkle", "dermal fibroblast",
    "fibroblast", "dermal aging", "dermal ageing",
] + SKIN_AGING_CONTEXT_KEYWORDS

PIGMENTATION_GENES = [
    "MC1R", "TYR", "TYRP1", "DCT", "OCA2", "SLC45A2", "SLC24A5",
    "MITF", "ASIP", "KITLG",
]
PIGMENTATION_KEYWORDS = [
    "pigmentation", "skin color", "skin colour", "melanin", "melanogenesis",
    "melanocyte", "uv-response pigmentation", "pigmentary aging", "pigmentary ageing",
] + SKIN_AGING_CONTEXT_KEYWORDS

BIOLOGICAL_DOMAINS = {
    "genomic_stability": {
        "genes": GENOMIC_STABILITY_GENES,
        "keywords": GENOMIC_STABILITY_KEYWORDS,
    },
    "mitochondrial_function": {
        "genes": MITOCHONDRIAL_FUNCTION_GENES,
        "keywords": MITOCHONDRIAL_FUNCTION_KEYWORDS,
    },
    "cellular_senescence": {
        "genes": CELLULAR_SENESCENCE_GENES,
        "keywords": CELLULAR_SENESCENCE_KEYWORDS,
    },
    "inflammation": {
        "genes": INFLAMMATION_GENES,
        "keywords": INFLAMMATION_KEYWORDS,
    },
    "oxidative_stress": {
        "genes": OXIDATIVE_STRESS_GENES,
        "keywords": OXIDATIVE_STRESS_KEYWORDS,
    },
    "barrier_epidermal_maintenance": {
        "genes": BARRIER_EPIDERMAL_MAINTENANCE_GENES,
        "keywords": BARRIER_EPIDERMAL_MAINTENANCE_KEYWORDS,
    },
    "extracellular_matrix": {
        "genes": EXTRACELLULAR_MATRIX_GENES,
        "keywords": EXTRACELLULAR_MATRIX_KEYWORDS,
    },
    "pigmentation": {
        "genes": PIGMENTATION_GENES,
        "keywords": PIGMENTATION_KEYWORDS,
    },
}

# A normal pipeline run covers the complete, balanced longevity framework.
# DEFAULT_DOMAIN_NAME remains for the single-domain filter API; it is no
# longer oxidative stress and does not control the full-pipeline default.
DOMAIN_PRIORITY = tuple(BIOLOGICAL_DOMAINS)
DEFAULT_DOMAIN_NAMES = DOMAIN_PRIORITY
DEFAULT_DOMAIN_NAME = DEFAULT_DOMAIN_NAMES[0]

# ---------------------------------------------------------------------------
# Step 2.2 - Skin RNA expression scoring (Human Protein Atlas / GTEx nTPM)
# ---------------------------------------------------------------------------
TISSUE_OF_INTEREST = "skin"

# (upper bound exclusive, category label, score) - evaluated in order.
SKIN_EXPRESSION_BINS = [
    (1.0, "Very low/not detected", 0),
    (10.0, "Low", 1),
    (100.0, "Moderate", 2),
    (float("inf"), "High", 3),
]

# ---------------------------------------------------------------------------
# Step 2.3 - GTEx skin eQTL and deCODE pQTL evidence
# ---------------------------------------------------------------------------
# p-value tiers shared by eQTL and pQTL scoring ("strongest association
# p-value", Methods 2.5). (upper bound exclusive, score, label)
QTL_PVALUE_TIERS = [
    (1e-8, 3, "Very strong"),
    (1e-5, 2, "Strong"),
    (5e-2, 1, "Weak"),
    (float("inf"), 0, "Not significant"),
]

# Bonus added to the eQTL score when a SNP has significant eQTL evidence in
# more than one relevant tissue/cell type ("eQTL scoring additionally
# considering evidence across multiple relevant tissues"), capped at 3.
# A tissue counts when the SNP appears in its GTEx significant-pair file,
# i.e. passes GTEx's per-gene significance threshold.
EQTL_MULTI_TISSUE_METHOD = "gtex-signif-pairs-v2"
EQTL_MULTI_TISSUE_BONUS = 1
EQTL_MULTI_TISSUE_MIN_COUNT = 2
MAX_QTL_SCORE = 3

# deCODE files hold genome-wide summary statistics for every variant, so a
# nominal p < 0.05 in one of several protein files is expected by chance.
# Only matches below the genome-wide threshold earn pQTL support; weaker
# matches are still reported but score 0.
PQTL_SIGNIFICANCE_PVALUE = 5e-8

PQTL_NO_MATCH_REASON = "No matching pQTL found in available proteomics files"
PQTL_NOT_SIGNIFICANT_REASON = (
    f"pQTL matches found, none below genome-wide significance (p < {PQTL_SIGNIFICANCE_PVALUE:g})"
)

# ---------------------------------------------------------------------------
# Step 2.4a - PubMed literature evidence
# ---------------------------------------------------------------------------
# PubMed vocabulary is grouped by the same eight peer domains used in Step 1.
# Each domain contributes four terms, preventing any one mechanism from
# dominating merely because it has more query synonyms. The groups are
# flattened below because literature evidence remains one gene-level query
# and one gene-level score, preserving the existing scoring architecture.
PUBMED_CONTEXT_KEYWORDS_BY_DOMAIN = {
    "genomic_stability": [
        "DNA damage", "DNA repair", "genomic instability", "telomere damage",
    ],
    "mitochondrial_function": [
        "mitochondrial dysfunction", "mitophagy", "mitochondrial biogenesis",
        "energy metabolism",
    ],
    "cellular_senescence": [
        "cellular senescence", "senescence-associated secretory phenotype",
        "cell cycle arrest", "senolytic",
    ],
    "inflammation": [
        "inflammaging", "NF-kappa B", "cytokine signaling", "innate immunity",
    ],
    "oxidative_stress": [
        "oxidative stress", "redox homeostasis", "antioxidant defense",
        "glutathione metabolism",
    ],
    "barrier_epidermal_maintenance": [
        "skin barrier", "epidermal homeostasis", "keratinocyte differentiation",
        "epidermal regeneration",
    ],
    "extracellular_matrix": [
        "extracellular matrix", "collagen remodeling", "elastin", "dermal fibroblast",
    ],
    "pigmentation": [
        "pigmentation", "melanogenesis", "melanocyte", "UV photobiology",
    ],
}
PUBMED_SHARED_CONTEXT_KEYWORDS = [
    "skin aging", "skin ageing", "photoaging", "skin longevity",
]
PUBMED_CONTEXT_KEYWORDS = PUBMED_SHARED_CONTEXT_KEYWORDS + [
    keyword
    for domain_keywords in PUBMED_CONTEXT_KEYWORDS_BY_DOMAIN.values()
    for keyword in domain_keywords
]
PUBMED_TOP_HITS = 5
NCBI_EUTILS_BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# (lower bound inclusive, score)
LITERATURE_SCORE_BINS = [
    (101, 3),
    (11, 2),
    (1, 1),
    (0, 0),
]

# ---------------------------------------------------------------------------
# Step 2.4b - Reactome pathway evidence
# ---------------------------------------------------------------------------
REACTOME_SPECIES = "Homo sapiens"
UNIPROT_REST_URL = "https://rest.uniprot.org/uniprotkb/search"

# Human Reactome stable IDs. The All Levels export includes pathway ancestors.
# See docs/biological_prioritization.md for the tier policy and mapping scope.
PATHWAY_DOMAIN_IDS = {
    "genomic_stability": {
        "direct": {
            "R-HSA-73894",  # DNA Repair
            "R-HSA-157579",  # Telomere Maintenance
        },
        "related": {
            "R-HSA-69306",  # DNA Replication
            "R-HSA-69620",  # Cell Cycle Checkpoints
        },
    },
    "mitochondrial_function": {
        "direct": {
            "R-HSA-1592230",  # Mitochondrial biogenesis
            "R-HSA-611105",  # Respiratory electron transport
            "R-HSA-5205647",  # Mitophagy
            "R-HSA-1268020",  # Mitochondrial protein import
        },
        "related": {
            "R-HSA-71403",  # Citric acid cycle (TCA cycle)
            "R-HSA-9663891",  # Selective autophagy
        },
    },
    "cellular_senescence": {
        "direct": {
            "R-HSA-2559583",  # Cellular Senescence, including SASP
        },
        "related": {
            "R-HSA-69620",  # Cell Cycle Checkpoints
            "R-HSA-5633007",  # Regulation of TP53 Activity
        },
    },
    "inflammation": {
        "direct": {
            "R-HSA-449147",  # Signaling by Interleukins
            "R-HSA-168898",  # Toll-like Receptor Cascades
            "R-HSA-380108",  # Chemokine receptors bind chemokines
            "R-HSA-5357956",  # TNFR1-induced NF-kappa-B signaling pathway
        },
        "related": {
            "R-HSA-1280215",  # Cytokine Signaling in Immune system
            "R-HSA-166658",  # Complement cascade
        },
    },
    "oxidative_stress": {
        "direct": {
            "R-HSA-174403",  # Glutathione synthesis and recycling
            "R-HSA-156590",  # Glutathione conjugation
            "R-HSA-3299685",  # Detoxification of Reactive Oxygen Species
            "R-HSA-9818027",  # NFE2L2 regulating anti-oxidant/detoxification enzymes
        },
        "related": {
            "R-HSA-9711123",  # Cellular response to chemical stress
            "R-HSA-9755511",  # KEAP1-NFE2L2 pathway
        },
    },
    "barrier_epidermal_maintenance": {
        "direct": {
            "R-HSA-6805567",  # Keratinization
            "R-HSA-6809371",  # Formation of the cornified envelope
            "R-HSA-9725554",  # Keratinocyte differentiation in interfollicular epidermis
        },
        "related": {
            "R-HSA-420029",  # Tight junction interactions
            "R-HSA-428157",  # Sphingolipid metabolism
        },
    },
    "extracellular_matrix": {
        "direct": {
            "R-HSA-1474244",  # Extracellular matrix organization
            "R-HSA-1474290",  # Collagen formation
            "R-HSA-1474228",  # Degradation of the extracellular matrix
            "R-HSA-1566948",  # Elastic fibre formation
        },
        "related": {
            "R-HSA-446728",  # Cell junction organization
        },
    },
    "pigmentation": {
        "direct": {
            "R-HSA-5662702",  # Melanin biosynthesis
            "R-HSA-9730414",  # MITF-M-regulated melanocyte development
            "R-HSA-9824585",  # Regulation of MITF-M-dependent genes involved in pigmentation
        },
        "related": {
            "R-HSA-8963691",  # Phenylalanine and tyrosine metabolism
        },
    },
}

PATHWAY_REASON_DIRECT = "Direct Reactome pathway match for the domain"
PATHWAY_REASON_RELATED = "Related Reactome pathway match for the domain"
PATHWAY_REASON_OTHER = "Other human Reactome annotation"
PATHWAY_REASON_NO_ANNOTATION = "No human Reactome pathway annotation found"
PATHWAY_REASON_NO_UNIPROT = "Gene was not mapped to a UniProt ID"


# ---------------------------------------------------------------------------
# Step 2.5 - Final evidence score and ranking
# ---------------------------------------------------------------------------
# Final score = 2 x pathway score + 1.5 x eQTL score + 1.5 x pQTL score
#             + skin expression score + 0.5 x literature score
SNP_PRIORITY_SCORE_WEIGHTS = {
    "pathway_score": 2.0,
    "eqtl_score": 1.5,
    "pqtl_score": 1.5,
    "skin_expression_score": 1.0,
    "literature_score": 0.5,
}

# Fraction of ranked SNPs assigned to each priority tier, applied in order on
# the score-sorted list (High first, then Medium, remainder is Low).
PRIORITY_HIGH_FRACTION = 0.40
PRIORITY_MEDIUM_FRACTION = 0.35
