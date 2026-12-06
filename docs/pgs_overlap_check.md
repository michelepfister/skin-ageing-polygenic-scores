# Overlap of published PGS with the prioritised SNP set

Ad-hoc check run on 2026-12-05 (not part of the pipeline; computed with inline
shell commands, no scripts added).

> **Snapshot note:** these counts use the earlier 269-SNP / 145-SNP results.
> The current `results/` (after the step 01 corrections) has 267 prioritised
> SNPs and a 140-SNP final panel, so the overlaps have not been recomputed.

## Method

- **Pipeline SNP sets**
  - `results/06_snp_priority_score.tsv`: 269 prioritised SNPs (before LD clumping)
  - `results/09_final_candidate_panel.tsv`: 145 SNPs (final panel)
- **PGS files**: PGS Catalog harmonised scoring files (`*_hmPOS_GRCh38.txt.gz`)
  in `published_PGS/<domain>/`.
- **Matching**: a pipeline SNP counts as overlapping if its rsID equals the
  score's `rsID`/`hm_rsID`, or its own GRCh38 position equals `hm_chr:hm_pos`.
  Combined multi-SNP rows (MC1R: rs1805005, rs1805008, rs1805009, rs1110400)
  are matched only at the row's own SNP position. Each pipeline SNP is counted
  once.
- **Allele check**: the pipeline risk allele (`STRONGEST_SNP_RISK_ALLELE`) is
  compared with the score's effect/other allele, directly or as the strand
  complement. `?` risk alleles cannot be checked. The inferred other allele can
  list several alleles (e.g. `A/G`); any of them counts.
- **Proximity (ECM only)**: score variants within 50 kb / 100 kb of each ECM SNP
  and how many have |weight| > 0.01.

## Summary

| PGS | Trait | Variants | Domain folder | Overlap, all prioritised (269) | Overlap, final panel (145) |
|---|---|---|---|---|---|
| PGS000243 | GDF-15 serum levels (Folkersen 2020) | 552,228 | mitochondrial_function* | 22 | 14 |
| PGS002143 | Hand grip strength (LDpred2) | 966,283 | mitochondrial_function | 35 | 21 |
| PGS004721 | Aspartate aminotransferase (PRSmix+, EUR) | 1,196,185 | mitochondrial_function | 62 | 35 |
| PGS020001 | Actinic keratosis (SBayesRC) | 6,794,567 | genomic_stability, extracellular_matrix | 160 | 91 |
| PGS000264 | MMP-1 serum levels (Folkersen 2020) | 552,116 | extracellular_matrix | 24 | 15 |
| PGS000265 | MMP-10 serum levels (Folkersen 2020) | 552,072 | extracellular_matrix | 22 | 15 |
| PGS000266 | MMP-12 serum levels (Folkersen 2020) | 552,021 | extracellular_matrix | 24 | 16 |
| PGS000267 | MMP-3 serum levels (Folkersen 2020) | 552,328 | extracellular_matrix | 24 | 16 |
| PGS000268 | MMP-7 serum levels (Folkersen 2020) | 552,052 | extracellular_matrix | 24 | 14 |

\* The PGS000243 file was in `published_PGS/mitochondrial_function/` when
checked but was no longer there later in the session.

All scores except PGS020001 are genome-wide with very small weights, so variant
overlap says little about how much of the score's weight the panel covers.
Relative to score size, PGS000243 and PGS002143 overlap about equally
(~2–2.5 panel SNPs per 100k score variants).

### Final-panel overlap by primary domain

Domain sizes in the final panel: pigmentation 44, genomic stability 52,
oxidative stress 20, inflammation 16, mitochondrial function 10,
extracellular matrix 3.

| PGS | Pigm. | Gen. stab. | Ox. stress | Inflam. | Mito. | ECM |
|---|---|---|---|---|---|---|
| PGS000243 | 4 | 3 | 2 | 4 | 1 | 0 |
| PGS002143 | 2 | 2 | 5 | 8 | 4 | 0 |
| PGS004721 | 13 | 5 | 6 | 7 | 3 | 1 |
| PGS020001 | 27 | 29 | 12 | 13 | 8 | 2 |
| PGS000264 | 3 | 3 | 2 | 6 | 1 | 0 |
| PGS000265 | 3 | 3 | 3 | 5 | 1 | 0 |
| PGS000266 | 3 | 4 | 3 | 5 | 1 | 0 |
| PGS000267 | 3 | 5 | 1 | 5 | 2 | 0 |
| PGS000268 | 3 | 5 | 2 | 3 | 1 | 0 |

## Notes per score

### PGS000243 (GDF-15)
Final-panel overlaps: rs1042602, rs1126809, rs6059655, rs9561585 (pigmentation);
rs1341665, rs3024495, rs3093664, rs7696323 (inflammation); rs13181, rs2293607,
rs2853677 (genomic stability); rs1695, rs7894367 (oxidative stress);
rs3087374 (mitochondrial function).
Lost between step 06 and 09: rs11807, rs12638862, rs12942547, rs1405689,
rs1481338, rs35063026, rs429358, rs6089956.
Not present in `results/scores/catalog_coverage_refresh/catalog_coverage.tsv`.

### PGS002143 (hand grip strength)
rs1805008 matched by rsID only because its pipeline row is a combined MC1R
record; it is a real match. No allele contradictions.

### PGS004721 (AST)
The file has no rsIDs (0 of 1,196,185 rows), so matching is by position only.
Final-panel allele check: 23 same, 2 complement (rs13181, rs7696323),
10 unknown, 0 contradicting. rs12247015, rs516286 and rs1799895 appear more
than once at the same position (likely multiallelic) and are counted once.

### PGS020001 (actinic keratosis)
All matches agree on rsID and position. Final panel: 72 same allele,
3 complement, 16 unknown, 0 contradicting. Weights are 100–1,000× larger than
in the other scores.

**Genomic stability: 29 of 52 final-panel SNPs (59 of 101 before clumping).**

| Locus (inferred from coordinates) | n | SNPs |
|---|---|---|
| 5p15.33 TERT | 11 | rs112290073 (+0.10), rs112333466 (+0.059), rs115451758 (−0.039), rs4635969 (−0.032), rs61748181, rs33987166, rs7726159, rs2853677, rs78340245, rs2735846, rs2853687 |
| 20q13.33 RTEL1 | 7 | rs2297439, rs6089763, rs190887884, rs6062496, rs34978822, rs73624724, rs41308088 |
| 3q26 TERC | 5 | rs55981864, rs9681784, rs75130944, rs114865682, rs2293607 |
| 7q31–32 POT1 | 4 | rs145967304, rs117694005, rs6968500, rs113374218 |
| 11q22 ATM | 1 | rs4753834 |
| 19q13 ERCC2 | 1 | rs13181 (strand complement) |

Strand-ambiguous (A/T or C/G) matches to verify with allele frequency
(`allelefrequency_effect`): rs145967304, rs75130944, rs2735846, rs6968500,
rs34978822.

**Extracellular matrix: 2 of 3 final-panel SNPs**: rs74780677 (COLGALT1,
w = −0.026) and rs1561220 (MMP-2, w = −0.003). Not included: rs17879749,
rs142375394.

## Extracellular matrix SNPs

| SNP | GWAS trait | Position (GRCh38) | In final panel |
|---|---|---|---|
| rs17879749 | Interstitial collagenase (MMP-1) levels, p = 2e-46 | 11:102,796,716 | yes |
| rs1561220 | 72 kDa type IV collagenase (MMP-2) levels, p = 7e-52 | 16:55,470,656 | yes |
| rs74780677 | Procollagen galactosyltransferase 1 (COLGALT1) levels, p = 1e-12 | 3:48,564,341 | yes |
| rs142375394 | MMP-2 levels, p = 3e-44 | 16:55,501,496 | no (step 06 only) |

None of the four is contained in any of the five MMP scores. Scores that do
contain ECM SNPs: PGS020001 (rs74780677 w = −0.026, rs1561220 w = −0.003) and
PGS004721 (rs74780677 only, w = +0.00039, position match).

All five MMP scores concentrate their weight in the chr11 MMP gene cluster.
Relative to rs17879749:

| Score | Large weights (|w| > 0.01) in whole score | Location of the main weight relative to rs17879749 |
|---|---|---|
| MMP-1, PGS000264 | 178 | ~22 kb downstream; largest weight in the score rs111501139 (+0.177); also rs529381 (+0.149), rs17860950 (−0.138), rs519806 (+0.123) |
| MMP-3, PGS000267 | 9 | All 9 are 14–30 kb away (largest rs479095, −0.014); same variants as in MMP-1 with the opposite sign (rs529381, rs1144397, rs1144399, rs471994, rs7118731, rs2097248) |
| MMP-10, PGS000265 | 22 | Peak 70–95 kb upstream (rs2846364 −0.048, rs6590984 −0.043); rs2071232 at 1.8 kb has w = +0.020; 2 large weights on chr19 ~48 Mb |
| MMP-12, PGS000266 | 28 | 27 of 28 on chr11 102–103 Mb; top rs615098 (+0.061) 53 kb downstream; nearest variant small (−0.0014 at 5 kb) |
| MMP-7, PGS000268 | 8 | None within 100 kb; peak at 102.50–102.56 Mb, ~240–300 kb upstream (rs11225304 +0.035, rs14983 +0.034) |

The MMP-2 (chr16) and COLGALT1 (chr3) SNPs have essentially no weight nearby
in any MMP score (largest |w| within 100 kb ≤ 0.0007).

Interpretation (unconfirmed): rs17879749 and the MMP-1 score's top signal are
probably the same locus captured by different variants. Confirming this needs an
LD check against the step 08 reference panel.

## Searching for other ECM scores

All 7,037 PGS Catalog scores were scanned (2026-12-05) for MMP, collagen,
COLGALT, TIMP, elastin, fibrillin, lysyl oxidase, skin ageing, wrinkles,
photoageing and keratosis.

- No PGS Catalog score exists for MMP-2 or COLGALT1 levels.
- The only MMP scores are the five Folkersen 2020 scores above.
- PGS002085 (seborrheic keratosis, LDpred2, 481,233 variants) contains none of
  the ECM SNPs.
- Best available catalog score for ECM overlap: **PGS020001** (2 of 3
  final-panel ECM SNPs; PGS004721 contains 1, rs74780677).
- Lead to check: OmicsPred (omicspred.org, Xu et al. 2023) for protein-level
  scores for MMP-2 / MMP-1 / COLGALT1 (not verified).
- rs17879749 and rs142375394 may be absent from many genome-wide scores because
  those scores are limited to common variant sets such as HapMap3 (variant
  frequencies not checked).
