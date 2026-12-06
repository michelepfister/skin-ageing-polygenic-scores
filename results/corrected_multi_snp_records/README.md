# Steps 01–09 with the multi-SNP record correction

Generated 2026-12-05 with
`GWAS_PIPELINE_RESULTS_DIR=results/corrected_multi_snp_records python run_pipeline.py --start-from 1 --stop-after 9`.
The previous outputs in `results/` were left unchanged.

**Correction (step 01, `pipeline/filter_gwas_catalog.py`):** GWAS Catalog
records whose `SNPS` field lists several variants are now classified as
haplotypes (`rs1; rs2`) or SNP×SNP interactions (`rs1 x rs2`). Their joint
p-value, risk-allele string and position list are no longer used for SNP
selection or p-value deduplication. A SNP from such a record is kept only if it
has its own single-SNP association that passes the same gene and trait filters.
Multi-SNP records stay in `01_gwas_associations.tsv` and are listed one row per
rsID in `01_multi_snp_associations.tsv`.

**Effect, compared with a control run using the same code and data but the old
step 01 behaviour:**

| | Old step 01 | Corrected |
|---|---|---|
| Prioritised SNPs (steps 01–07) | 269 | 267 |
| Final panel (step 09) | 142 | 140 |
| Pigmentation, final panel | 43 | 41 |
| Other domains | unchanged | unchanged |

- Removed: rs1805008 and rs1110400 (MC1R). Their only support was the
  haplotype records from PMID 25963972.
- Statistics reassigned to the SNP's own association: rs1805005 (p 1E-13 →
  3E-11) and rs1805009 (p 3E-16 → 6E-12). Both now come from PMID 36672889
  (Fitzpatrick skin colour), with their own position and risk allele (T and C).
- No evidence value or priority score changed. Only the overall `RANK` and the
  within-pigmentation ranks shifted.

**Not caused by this correction:** the stored `results/` final panel has 145
SNPs, whereas a fresh run with the old step 01 gives 142. The stored step 06
table has different `PATHWAY_SCORE` values for 187 SNPs. This means `results/`
was generated before the current pathway-evidence code, and the different
priority scores change which SNPs step 08 keeps as LD index SNPs (around
RTEL1 and MC1R).
