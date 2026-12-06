# Step 03 eQTL/pQTL evidence correction

Generated 2026-12-06 with `python run_pipeline.py --start-from 3 --stop-after 9`,
followed by steps 10–13 and the PGS benchmarks for all nine traits. The
top-level `results/` files and `results/scores/` now hold the corrected run.
The previous outputs remain on `main` at commit `a0c7d0d`.
[`snp_score_changes.tsv`](snp_score_changes.tsv) compares every SNP before and
after the correction.

Steps 01, 02, 04 and 05 were not affected, so they were not rerun.

## Corrections (`pipeline/eQTL_pQTL.py`, `pipeline/config.py`)

1. **eQTLs come from all GTEx significant variant–gene pairs.**
   - **Before:** step 03 read the GTEx eGenes summary files. These list only the
     strongest variant per gene, so a SNP matched only if it was that lead variant.
   - **Now:** it reads the `*.v10.eQTLs.signif_pairs.parquet` files for the same
     three tissues: sun-exposed skin, non-sun-exposed skin and cultured fibroblasts.
   - **Matching:** GTEx has no rsIDs in these files, so SNPs are matched on GRCh38
     chromosome and position. A known GWAS risk allele must be GTEx's reference
     or alternative allele, on either strand.
   - **Multi-tissue bonus:** a SNP counts as an eQTL in a tissue when it appears
     in that tissue's significant-pairs file. The bonus applies to two or more
     tissues (`EQTL_MULTI_TISSUE_METHOD = gtex-signif-pairs-v2`).
   - **New column `EQTL_GENES`:** the eQTL target genes. They are not always the
     SNP's mapped gene.
2. **pQTL support requires genome-wide significance (p < 5e-8).**
   - **Before:** any match with p < 0.05 in any of the 11 deCODE protein files
     scored 1. With 11 files that happens by chance for about 43% of SNPs.
   - **Now:** matches with p ≥ 5e-8 are still reported (`PQTL_MATCHED_FILES`,
     `PQTL_MIN_PVALUE`) but score 0. They are labelled `PQTL = No` with reason
     "pQTL matches found, none below genome-wide significance".
   - **New column `PQTL_SIGNIFICANT_FILES`:** the proteins that reach the threshold.
3. **deCODE rows that list several rsIDs** (for example `rs11418587,rs148099896`)
   are now matched. Before, they were missed: 6 SNPs appeared to have no pQTL
   match at all. None of them reaches p < 5e-8.
4. **Indels are matched at the VCF anchor base.** GTEx (like VCF and 1000
   Genomes) places an insertion or deletion at the base before the event,
   whereas the GWAS Catalog reports the first inserted or deleted base. GTEx
   indel positions are therefore shifted by one before matching. This adds
   eQTL evidence for two indels:
   - rs757820539 (BRCA1/NBR2): eQTL in all three tissues, score 0 → 3. Its
     domain rank rises from 24 to 1, but it is missing from the 1000G EUR
     reference, so it stays unresolved and outside the panel (see
     [Step 9 policy](../../docs/final_candidate_panel.md)).
   - rs149579663 (RTEL1): eQTL in two tissues, score 0 → 3, rank 29 → 3. It
     ties with other RTEL1 SNPs, loses the GWAS p-value tie-break to rs8114049
     and is LD-redundant with it (r² = 0.21), so the panel is unchanged.

Reading the parquet files requires `pyarrow`, which has been added to
`requirements.txt` and `pyproject.toml`.

## Effect on step 03

| | Before | After |
|---|---|---|
| SNPs with eQTL evidence | 8 | 114 |
| eQTL score 3 / 2 / 1 / 0 | 8 / 0 / 0 / 259 | 82 / 10 / 22 / 153 |
| eQTL in ≥ 2 tissues | 1 | 78 |
| eQTL target includes the SNP's mapped gene | 3 of 8 | 64 of 114 |
| SNPs with pQTL support | 238 flagged "Yes" (any match) | 27 |
| pQTL score 3 / 2 / 1 / 0 | 27 / 1 / 94 / 145 | 27 / 0 / 0 / 240 |

The 27 SNPs with pQTL support are all at p < 1e-8. 26 of them are
oxidative-stress SNPs at the GST, GSR, GSS and APOE loci. The other is the
pigmentation SNP rs6142102, which lies near GSS on chromosome 20. rs6059655
(RALY, p = 2e-7) lost its former score of 2.

eQTL scores by domain after the correction (score 0 / 1 / 2 / 3):

| Domain | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| extracellular_matrix | 2 | 1 | 0 | 1 |
| genomic_stability | 60 | 13 | 2 | 26 |
| inflammation | 12 | 0 | 0 | 16 |
| mitochondrial_function | 5 | 1 | 2 | 7 |
| oxidative_stress | 15 | 2 | 1 | 21 |
| pigmentation | 59 | 5 | 5 | 11 |

## Effect on steps 06–09

- **Priority scores:** 99 SNPs increased, 55 decreased and 113 are unchanged.
- **Within-domain ranks:** they changed noticeably. The Spearman correlation
  between old and new domain ranks is shown below:

  | Domain | Spearman correlation |
  |---|---|
  | genomic stability | 0.77 |
  | mitochondrial function | 0.76 |
  | pigmentation | 0.71 |
  | inflammation | 0.63 |
  | oxidative stress | 0.58 |
  | extracellular matrix | 1.00 (4 SNPs) |

- **Reference matching:** unchanged, because the SNP set is the same. 237
  unique, 18 missing, 12 ambiguous and 7 unevaluable; 1,582 LD pairs audited.
- **Final panel:** 141 SNPs instead of 140, with 89 LD-redundant instead of 90.
  Genomic stability has 51 instead of 50; the other domains are unchanged
  (pigmentation 41, oxidative stress 20, inflammation 16, mitochondrial
  function 10, extracellular matrix 3).
- **Panel membership:** 133 SNPs are kept, 7 left and 8 entered. Every change is
  a swap of the representative SNP inside the same LD cluster:

| Locus | Left | Entered |
|---|---|---|
| TERT | rs2735846, rs7726159 | rs2736098, rs33961405, rs7705526 |
| RTEL1 | rs34978822 | rs35640778 |
| SOD3 | rs2536512 | rs1405689 |
| OCA2 | rs4074658, rs4778138, rs6497263 | rs35795965, rs4778241, rs895829 |

## Effect on scores and PGS benchmarks (steps 10–13)

Spearman correlation with the published PGS, before → after:

| Trait | Domain | PGS | Equal | Weighted | Biological |
|---|---|---|---|---|---|
| Actinic keratosis | extracellular_matrix | PGS020001 | -0.028 → -0.028 | -0.031 → -0.031 | -0.031 → -0.031 |
| Actinic keratosis | genomic_stability | PGS020001 | 0.066 → 0.065 | 0.074 → 0.079 | 0.077 → 0.084 |
| Aspartate aminotransferase | mitochondrial_function | PGS004721 | 0.050 → 0.051 | 0.029 → 0.027 | 0.029 → 0.027 |
| C-reactive protein | inflammation | PGS004335 | 0.045 → 0.053 | 0.169 → 0.173 | 0.169 → 0.173 |
| Ease of skin tanning | pigmentation | PGS001937 | 0.319 → 0.319 | 0.383 → 0.383 | 0.408 → 0.408 |
| Gamma glutamyltransferase | oxidative_stress | PGS004336 | 0.028 → 0.032 | 0.047 → 0.056 | 0.048 → 0.056 |
| Hand grip strength | mitochondrial_function | PGS002143 | 0.038 → 0.035 | -0.020 → -0.023 | -0.013 → -0.018 |
| Inflammatory bowel disease | inflammation | PGS000017 | -0.015 → -0.015 | 0.062 → 0.062 | 0.065 → 0.066 |
| LOX-1 protein levels | oxidative_stress | PGS000260 | 0.010 → 0.014 | -0.032 → -0.023 | -0.032 → -0.024 |
| Skin color | pigmentation | PGS001897 | 0.300 → 0.300 | 0.333 → 0.333 | 0.342 → 0.333 |

The retained SNP counts per score are unchanged. The equal and weighted scores
move only where a panel SNP was swapped for an LD partner. The biological score
also reflects the new evidence weights. All changes are small (|Δ| < 0.01).

## Remaining limitations

- The pQTL files cover only GSTs, GSR, GSS, APOE and APOC1, so strong pQTL
  support is effectively limited to oxidative-stress loci.
- An eQTL or pQTL match does not show that the GWAS and QTL signals share a
  causal variant; that would need colocalisation.
