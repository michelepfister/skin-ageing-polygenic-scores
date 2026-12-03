# Domain-specific Reactome pathway comparison

The rerun used the same 269 Step 7 candidates, Step 1–4 inputs, evidence-layer
weights, and 525 LD reference samples. It used PLINK
with an r² threshold of 0.2 and a window of 500 kb.
The genotype file fingerprints and PLINK version match the baseline manifest.
Each change in the total priority score equalled twice the pathway score change.

Step 5 scored 104 genes across eight domains. GSR received a pathway score of
3 in oxidative stress through R-HSA-3299685 and R-HSA-9818027.
The source was the existing local Reactome UniProt All Levels export with
SHA-256 `3796b3368f673bea7b641ff80a2a2eb08034625b94d0cccdc88ce1505b03b438`.

| Primary domain | Candidates | SNPs scoring 3 before → after | Pathway score changed | Domain rank changed | Final panel before → after |
|---|---:|---:|---:|---:|---:|
| Genomic stability | 101 | 0 → 74 | 74 | 73 | 52 → 50 |
| Mitochondrial function | 15 | 0 → 14 | 14 | 15 | 10 → 10 |
| Cellular senescence | 0 | 0 → 0 | 0 | 0 | 0 → 0 |
| Inflammation | 28 | 0 → 22 | 25 | 17 | 16 → 16 |
| Oxidative stress | 39 | 37 → 37 | 2 | 8 | 20 → 20 |
| Barrier and epidermal maintenance | 0 | 0 → 0 | 0 | 0 | 0 → 0 |
| Extracellular matrix | 4 | 0 → 4 | 4 | 0 | 3 → 3 |
| Pigmentation | 82 | 1 → 69 | 68 | 78 | 44 → 43 |
| **Total** | 269 | 38 → 220 | 187 | 191 | 145 → 142 |

The final panel retained 140 of the original SNPs. Two SNPs entered and five left.

| Final panel change | SNPs |
|---|---|
| Entered | rs1805007, rs8114049 |
| Left | rs149579663, rs35096708, rs4268748, rs6062496, rs6089763 |

Domains with zero candidates have no representation in this dataset. Tests
cover the tier rules for all eight domains. Differences in pathway coverage
can still affect the distribution of scores across domains.

[SNP-level comparison](snp_comparison.tsv) · [Revised final panel](09_final_candidate_panel.tsv) ·
[Revised panel audit](09_final_candidate_panel_audit.tsv) · [LD manifest](08_domain_ld_clumped_snps.manifest.json)
