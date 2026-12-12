# Corrections and updates to Steps 1–9

Steps 1, 3 and 5 were corrected four times between 3 and 7 December 2026, and
the deCODE pQTL input was expanded on 9 December. The changes are listed in the
order they were made. Counts are for the run directly before and after each
change. The current `results/` include all five. Earlier outputs remain in git
history at the commits given.

| Date | Correction | Step | Prioritised SNPs | Final panel |
|---|---|---|---|---|
| 3 Dec | Domain-specific Reactome pathways | 5 | 269 → 269 | 145 → 142 |
| 5 Dec | Multi-SNP GWAS Catalog records | 1 | 269 → 267 | 142 → 140 |
| 6 Dec | Whole-word trait keyword matching | 1 | 267 → 267 | 140 → 140 |
| 6–7 Dec | eQTL/pQTL evidence | 3 | 267 → 267 | 140 → 141 |
| 9 Dec | Expanded deCODE pQTL files | 3 | 267 → 267 | 141 → 141 |

## 1. Domain-specific Reactome pathways (Step 5)

**Before:** pathway evidence matched Reactome pathway *names* against keywords
for oxidative stress, glutathione and ROS. Tier 3 meant direct oxidative-stress
pathway membership, whatever the SNP's domain, so almost only oxidative-stress
SNPs could score 3.

**Now:** each domain has its own direct and related Reactome stable IDs
(`PATHWAY_DOMAIN_IDS` in `pipeline/config.py`), and a SNP is scored against the
pathways of its own primary domain. The All Levels export includes pathway
ancestors.

**Effect** (same 269 candidates, inputs, weights and LD settings):

| Primary domain | Candidates | SNPs scoring 3 | Final panel |
|---|---:|---:|---:|
| Genomic stability | 101 | 0 → 74 | 52 → 50 |
| Mitochondrial function | 15 | 0 → 14 | 10 → 10 |
| Inflammation | 28 | 0 → 22 | 16 → 16 |
| Oxidative stress | 39 | 37 → 37 | 20 → 20 |
| Extracellular matrix | 4 | 0 → 4 | 3 → 3 |
| Pigmentation | 82 | 1 → 69 | 44 → 43 |
| **Total** | 269 | 38 → 220 | 145 → 142 |

Pathway scores changed for 187 SNPs. Because the pathway weight is 2, each
priority score changed by twice the pathway change. The panel kept 140 of its
SNPs: rs1805007 and rs8114049 entered; rs149579663, rs35096708, rs4268748,
rs6062496 and rs6089763 left. Commit `552817a` holds the full comparison.

## 2. Multi-SNP GWAS Catalog records (Step 1)

**Before:** records whose `SNPS` field lists several variants, such as
haplotypes (`rs1; rs2`) and SNP×SNP interactions (`rs1 x rs2`), were treated
like single-SNP records. Their joint p-value, risk-allele string and positions
were used for SNP selection and p-value deduplication.

**Now:** these records never enter SNP selection. A SNP listed in one is kept
only if it has its own single-SNP association that passes the same gene and
trait filters. Multi-SNP records stay in `01_gwas_associations.tsv` and are
listed one row per rsID in `01_multi_snp_associations.tsv`.

**Effect:**

- rs1805008 and rs1110400 (MC1R) were removed. Their only support was the
  haplotype records from PMID 25963972.
- rs1805005 and rs1805009 now take their statistics from their own association
  in PMID 36672889 (Fitzpatrick skin colour): p 1E-13 → 3E-11 and
  3E-16 → 6E-12, with their own position and risk allele (T and C).
- 269 → 267 prioritised SNPs and 142 → 140 in the final panel, all in
  pigmentation (43 → 41). No evidence value or priority score changed; only
  ranks shifted.

Commit `6724f15` holds the full run.

## 3. Whole-word trait keyword matching (Step 1)

**Before:** trait keywords matched as substrings anywhere in `DISEASE/TRAIT`,
so `redox` matched "Thioredoxin" and `collagen` matched "collagenase".

**Now:** keywords match whole words or phrases only. Spaces and hyphens are
interchangeable (`cell-cycle arrest` = `cell cycle arrest`), and the last word
may take a regular plural ending. Compound names that should still match are
listed as explicit keywords:

| Domain | Added keyword | Traits it covers |
|---|---|---|
| extracellular_matrix | `collagenase` | Interstitial collagenase (MMP-1), 72 kDa type IV collagenase (MMP-2) |
| extracellular_matrix | `procollagen` | Procollagen galactosyltransferase 1 (COLGALT1) |
| oxidative_stress | `thioredoxin` | TXNDC12; thioredoxin-dependent peroxide reductase (PRDX3) |
| oxidative_stress | `peroxiredoxin` | Peroxiredoxin-1 (PRDX1) |
| oxidative_stress | `hydroxyacylglutathione hydrolase` | Glyoxalase II (HAGH), at APOE |

**Effect:** none on the outputs. All three Step 1 files are byte-identical to
the run before: 409 associations, 2 multi-SNP records and 267 SNPs. Without the
added keywords, whole-word matching alone would have dropped 10 associations:
all 5 in extracellular matrix (the whole domain), and 5 associations covering
4 SNPs in oxidative stress (rs111812549, rs7894367, rs2356552, rs11211133).

Commit `6724f15` holds the full run.

## 4. eQTL/pQTL evidence (Step 3)

**Before:** eQTLs came from the GTEx eGenes files, which list only the lead
variant per gene, and any pQTL match with p < 0.05 in any deCODE file scored 1.

**Now:**

- eQTLs come from all GTEx significant variant–gene pairs in the three skin and
  fibroblast tissues, matched on GRCh38 position and alleles.
- pQTL support requires genome-wide significance (p < 5e-8).
- deCODE rows listing several rsIDs are matched.
- Indels are matched at the VCF anchor base.

**Effect:** SNPs with eQTL evidence went from 8 to 114. SNPs flagged with pQTL
support went from 238 (any match) to 27 (genome-wide significant). The final panel went from 140 to 141. Every panel change
swapped one SNP for another in the same LD cluster (TERT, RTEL1, SOD3, OCA2).
Benchmark agreement changed by less than 0.01 in every comparison.

The full write-up and a per-SNP comparison are in
[`results/corrected_qtl_evidence/`](../results/corrected_qtl_evidence/README.md).

## 5. Expanded deCODE pQTL files (Step 3)

**Before:** pQTL evidence came from 11 deCODE protein files covering the GSTs,
GSR, GSS, APOE and APOC1, so strong pQTL support was limited to
oxidative-stress loci.

**Now:** Step 3 reads 33 deCODE protein files. The pQTL rules from correction 4
are unchanged.

**Effect:** SNPs with genome-wide significant pQTL support went from 27 to 40:
26 in oxidative stress, 12 in inflammation, 1 in extracellular matrix and 1 in
pigmentation. The new support comes from the CRP, NF-κB p105 (NFKB1), STAT3 and
MMP-1 files. Priority scores changed for 13 SNPs, but the final panel kept the
same 141 SNPs. Among the benchmarks, only the biological score for C-reactive
protein moved, from ρ = 0.173 to 0.174.

Commit `e3e4732` holds the rerun.
