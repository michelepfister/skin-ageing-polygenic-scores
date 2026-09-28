"""Oxidative-stress SNP prioritization pipeline.

Implements, step by step, the Methods section of the report "An Integrative
Evidence-Based Framework for Prioritizing Oxidative-Stress-Related SNPs in
Skin Health":

    2.1 Filter GWAS Catalog for oxidative stress / skin-aging relevant SNPs
    2.2 Skin expression evidence (Human Protein Atlas / GTEx nTPM)
    2.3 GTEx skin eQTL and deCODE pQTL evidence
    2.4 Pathway (Reactome) and literature (PubMed) evidence
    2.5 Final evidence score and ranking

Each step reads the output of the previous step (or a raw database file) and
writes a TSV file to ``results/`` similar to the tables shown in the report's
supplement.
"""

__version__ = "1.0.0"
