# Step 01 with whole-word trait keyword matching

Generated 2026-12-06 with
`GWAS_PIPELINE_RESULTS_DIR=results/corrected_keyword_matching python run_pipeline.py --start-from 1 --stop-after 1`.
The code includes the multi-SNP correction, so the control is
`results/corrected_multi_snp_records/`. Neither that folder nor `results/` was
changed.

**Correction (`pipeline/filter_gwas_catalog.py`, `pipeline/config.py`):** trait
keywords used to match as substrings anywhere in `DISEASE/TRAIT`. Now they
match only whole words or phrases:

- `redox` no longer matches `Thioredoxin`, and `collagen` no longer matches
  `collagenase`.
- Spaces and hyphens are interchangeable (`cell-cycle arrest` = `cell cycle
  arrest`, `nf-kb` = `NF kB` = `NFkB`).
- The last word may take a regular plural ending (`-s`/`-es`).

Compound names that should still match are now listed as explicit keywords:

| Domain | Added keyword | Traits it covers |
|---|---|---|
| extracellular_matrix | `collagenase` | Interstitial collagenase (MMP-1), 72 kDa type IV collagenase (MMP-2) |
| extracellular_matrix | `procollagen` | Procollagen galactosyltransferase 1 (COLGALT1) |
| oxidative_stress | `thioredoxin` | TXNDC12; thioredoxin-dependent peroxide reductase (PRDX3) |
| oxidative_stress | `peroxiredoxin` | Peroxiredoxin-1 (PRDX1) |
| oxidative_stress | `hydroxyacylglutathione hydrolase` | Glyoxalase II (HAGH), at APOE |

**Effect:** all three step 01 files are byte-identical to the control: 409
associations, 2 multi-SNP records and 267 SNPs. Domain coverage is unchanged:

| Domain | Associations | SNPs |
|---|---|---|
| genomic_stability | 135 | 101 |
| pigmentation | 157 | 80 |
| oxidative_stress | 47 | 39 |
| inflammation | 39 | 28 |
| mitochondrial_function | 26 | 15 |
| extracellular_matrix | 5 | 4 |
| cellular_senescence | 0 | 0 |
| barrier_epidermal_maintenance | 0 | 0 |

Steps 02–09 read only step 01 outputs, so they are unchanged and were not
rerun.

Without the explicit keywords, whole-word matching alone would drop 10
associations:

- **extracellular_matrix:** all 5 associations, so all 4 SNPs and the whole
  domain.
- **oxidative_stress:** 5 associations and 4 SNPs (rs111812549, rs7894367,
  rs2356552, rs11211133). rs429358 would stay, because its own lead
  association is "Redox-regulatory protein FAM213A levels".
