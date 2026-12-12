"""Multi-domain SNP prioritization pipeline for skin ageing and longevity.

Prioritises variants across eight biological domains (genomic stability,
mitochondrial function, cellular senescence, inflammation, oxidative stress,
barrier and epidermal maintenance, extracellular matrix and pigmentation).
Steps 1-9 build the candidate panel:

    1 Filter the GWAS Catalog by domain gene and trait keyword
    2 Skin expression evidence (Human Protein Atlas / GTEx nTPM)
    3 GTEx skin eQTL and deCODE pQTL evidence
    4 Literature evidence (PubMed)
    5 Pathway evidence (Reactome)
    6 SNP priority score
    7 Within-domain normalisation and ranking
    8 Biology-aware LD clumping within domains
    9 Final candidate-panel assembly and QC

Optional Steps 10-13 build trait-specific genetic scores and compare them with
published polygenic scores. Each step reads the output of the previous step
(or a raw database file) and writes its tables to ``results/``.
"""

__version__ = "1.0.0"
