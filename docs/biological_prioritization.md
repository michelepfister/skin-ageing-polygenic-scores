# Biological prioritization and domain ranking

Steps 6 and 7 retain every input SNP and prepare a single annotated table for
domain-aware selection in Step 8. They do not perform LD clumping, PRS construction,
or candidate filtering. `SNP_PRIORITY_SCORE` is the weighted biological evidence
score; it is not a probability or an estimated genetic effect.

## Data flow and output contract

The existing architecture is a branching evidence pipeline: Step 3 supplies the
one-row-per-SNP backbone, while Steps 2, 4 and 5 supply gene-level evidence tables.
Step 5 is not a SNP table and therefore cannot serve as the row-count baseline.
Step 6 preserves all Step 3 columns (including GWAS p-values, QTL annotations and
domain identifiers) and adds the integrated evidence scores and explanation.
Gene-level evidence files remain separate provenance artifacts; their rows are
not joined directly because that would multiply SNP rows.

- Step 6 writes `results/06_snp_priority_score.tsv`.
- Step 7 reads that file and writes `results/07_domain_normalized_ranked_snps.tsv`.
- Both outputs contain exactly the same unique SNP identifiers as Step 3.
- Invalid, blank or duplicate SNP identifiers cause an error, never deduplication.
- Step 7 requires nonempty `PRIMARY_DOMAIN` values and does not infer identifiers.
  Existing values such as `genomic_stability`, `inflammation` and
  `oxidative_stress` are used without renaming. `DOMAIN_TAGS` does not cause
  duplication into multiple ranking groups.
- Step 6 orders by descending score, then ascending SNP identifier. Step 7 orders
  by domain identifier, domain rank, then SNP identifier (lexicographic).
- Empty tables with the required schema remain empty with output columns present.

## Step 5 Reactome pathway evidence by domain

Step 5 joins gene-to-UniProt mappings to human entries in Reactome's
[UniProt All Levels export](https://reactome.org/download-data). It groups
isoform accessions with the base protein accession for every gene and counts
each stable pathway ID once per gene. The export includes ancestor pathways,
so a mapped subpathway can also supply evidence through its listed ancestor.

Each gene gets one row per domain. The highest available tier determines
the score. The domain's direct pathways describe core processes, while its
related pathways support those processes through a broader or adjacent mechanism.

| Score | Rule |
|---|---|
| 3 | A stable pathway ID matches the domain's direct list |
| 2 | A stable pathway ID matches the domain's related list |
| 1 | The gene has other human Reactome pathway annotations |
| 0 | No mapped human pathway is available |

`PATHWAY_REASON` records the tier and `UNIPROT_LOOKUP_STATUS` distinguishes
lookup status. For tiers 3 and 2, `RELEVANT_REACTOME_IDS` and
`RELEVANT_REACTOME_PATHWAYS` record the matching annotations.

The [mapping in configuration](../pipeline/config.py) lists the full sets of
direct and related IDs. Examples of direct pathways are shown below.

| Primary domain | Example direct pathway |
|---|---|
| Genomic stability | [DNA Repair](https://reactome.org/content/detail/R-HSA-73894) |
| Mitochondrial function | [Mitochondrial biogenesis](https://reactome.org/content/detail/R-HSA-1592230) |
| Cellular senescence | [Cellular Senescence](https://reactome.org/content/detail/R-HSA-2559583) |
| Inflammation | [Signaling by Interleukins](https://reactome.org/content/detail/R-HSA-449147) |
| Oxidative stress | [Detoxification of Reactive Oxygen Species](https://reactome.org/content/detail/R-HSA-3299685) |
| Barrier and epidermal maintenance | [Formation of the cornified envelope](https://reactome.org/content/detail/R-HSA-6809371) |
| Extracellular matrix | [Collagen formation](https://reactome.org/content/detail/R-HSA-1474290) |
| Pigmentation | [Melanin biosynthesis](https://reactome.org/content/detail/R-HSA-5662702) |

The previous manual GSR override was retired. The local export links
`P00390-1` and `P00390-2` to ROS detoxification, so GSR earns tier 3 in
oxidative stress through the common isoform rule. [Reactome GSR annotation](https://reactome.org/content/detail/R-HSA-3322998)

Step 6 uses the pathway score for the SNP's primary domain. It can also read
historical gene-only pathway tables for reproduction and logs when it uses
their original scores. Rerun Step 5 to obtain domain-specific pathway evidence.

## Step 6 methodology review

The retained heuristic is:

```
SNP_PRIORITY_SCORE = 2.0 * PATHWAY_SCORE
                   + 1.5 * EQTL_SCORE
                   + 1.5 * PQTL_SCORE
                   + 1.0 * SKIN_EXPRESSION_SCORE
                   + 0.5 * LITERATURE_SCORE
```

All five upstream scores use bounded 0–3 evidence tiers. The total ranges from
0 to 19.5 with the default weights. Additional sample-dependent normalization
before summation is unnecessary: dividing every layer by 3 would only rescale
the total, preserving its ranking. Standardizing against the observed cohort
would change the meaning of these explicit weights. If tier scales change,
revisit their comparability before changing the formula.

The weights are defensible as transparent prior preferences for exploratory
prioritization, but have not been validated as optimal for skin ageing or
longevity. Pathway evidence contributes at most 6 points, each QTL layer 4.5,
expression 3 and literature 1.5. GWAS significance remains an independent,
preserved annotation: mixing p-values from heterogeneous traits and study sizes
into this biological score would make interpretation harder.

For each gene-level layer, the maximum over a SNP's mapped genes is used.
Duplicate gene records (for example multiple tissues) also use their maximum,
so input row order cannot change the score. Missing support contributes zero;
original missing QTL values are preserved. Zero means no available supporting
evidence, not demonstrated absence of biological activity. Nonmissing scores
outside 0–3, nonnumeric scores and infinities are rejected.

Limitations and recommended follow-up analyses:

- Annotation and publication density favor well-studied genes. All domains can
  reach tier 3, and their Reactome coverage and breadth of annotated processes
  can still differ. The pathway mapping is curated for this analysis.
- Expression, eQTL, pQTL and pathway evidence can be correlated. Their sum can
  double-count related evidence; it is not five independent confirmations.
- Gene maxima favor SNPs assigned to more genes, and different layers may select
  different genes. They do not establish one coherent causal mechanism.
- eQTL evidence uses all GTEx v10 significant variant–gene pairs in two skin
  tissues and cultured fibroblasts, matched on GRCh38 position and alleles. The
  eQTL target gene (`EQTL_GENES`) need not be the SNP's mapped gene.
- pQTL evidence covers only the deCODE proteins downloaded locally (GSTs, GSR,
  GSS, APOE and APOC1), so in practice only oxidative-stress loci can earn
  strong pQTL support. Because these files contain every variant, a nominal
  p < 0.05 in one of several proteins is expected by chance; pQTL support
  therefore requires genome-wide significance (p < 5e-8).
- Lack of a match cannot establish lack of regulatory function.
- QTL significance does not establish shared causality with a GWAS signal.
  The [GTEx Consortium atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC7737656/)
  uses colocalization to assess whether GWAS and QTL signals share a causal variant.
- Before downstream selection, assess weight sensitivity and leave-one-layer-out
  rank stability, audit domain-specific annotation coverage, and validate against
  independent functional data. These are proposed analyses, not performed here.

Legacy `RANK`, `PRIORITY` and `MAIN_REASON` remain for compatibility. `RANK` is
only the global display position; `PRIORITY` uses the historical 40%/35%/remainder
cutoffs and can split tied scores. Neither should determine domain-aware
selection. `MAIN_REASON` is an automatic evidence summary, not causal inference.

## Step 7 method selection

| Method | Assessment for these discrete evidence scores |
|---|---|
| Within-domain rank percentile | Selected: transparent, bounded, insensitive to score spacing and compatible with ties |
| Raw rank | Useful locally, but rank 10 has different meaning in domains of 10 and 100 SNPs |
| Inverse-normal rank transformation | Adds an unnecessary distributional assumption and awkward extreme/singleton handling |
| Min–max scaling | Depends on domain score extremes; undefined for constant scores without a special rule |
| Z-score | Sensitive to distribution and extremes; undefined at zero variance and unbounded |
| Median/IQR robust scaling | Less sensitive to extremes, but often undefined when coarse scores have zero IQR |

This is a design choice for ordinal prioritization, not a claim that percentiles
remove all biological or ascertainment bias. Small domains have coarse resolution;
a top SNP with weak absolute evidence still receives 1.0. Retain `SNP_PRIORITY_SCORE`
and `DOMAIN_SIZE` when interpreting the percentile. Normalization does not equalize
domain representation or establish equivalent biological strength across domains.

## Exact ranking definitions

Within each `PRIMARY_DOMAIN`, let N be the number of SNPs, including missing
scores. Finite scores receive competition rank R = 1 + the number of strictly
higher finite scores. Ties receive identical ranks (for example 1, 1, 3).
Missing scores share rank 1 + the number of finite scores and follow all finite
scores. Their identifiers provide deterministic display order only.

For finite scores and N > 1:

```
DOMAIN_PERCENTILE = 1 - (DOMAIN_RANK - 1) / (DOMAIN_SIZE - 1)
```

Best finite scores receive 1.0. Missing scores receive 0.0 except in singleton
domains: all singletons receive 1.0, explicitly giving the singleton requirement
precedence. All-missing nonsingleton domains have rank 1 and percentile 0.0.
All-equal finite domains have rank 1 and percentile 1.0. Bottom ties need not
reach zero. With scores [10, 10, 5, missing, missing], ranks are [1, 1, 3, 4, 4]
and percentiles are [1, 1, 0.5, 0, 0]. These are rescaled competition ranks, not
an empirical CDF or pandas' default percentile-rank convention.

Step 7 preserves every Step 6 column and its values, including `SNP_PRIORITY_SCORE`,
and adds (or recomputes on rerun):

| Column | Meaning |
|---|---|
| `DOMAIN_RANK` | Integer competition rank within the primary domain |
| `DOMAIN_PERCENTILE` | Relative position on the scale defined above |
| `DOMAIN_SIZE` | Total SNP count in the primary domain, including missing scores |

## Reproducibility and future stages

Run only these stages against existing evidence snapshots:

```bash
python run_pipeline.py --start-from 6 --stop-after 7
python -m pipeline.snp_priority_score --help
python -m pipeline.domain_ranking --help
```

These stages use no network calls or randomness. Fixed input tables, configuration
and software versions produce deterministic TSVs; permuting input rows does not
change the results. Archive the evidence files, configuration, dependency versions
and upstream database/cache snapshots for thesis reproducibility. Earlier PubMed
and annotation queries may change over time.

The combined Step 7 table supplies domain memberships, original biological scores
and within-domain ordering for [Step 8 LD clumping](ld_clumping.md). That stage
uses rsID matching against the EUR GRCh38 reference and genotype-correlation r²,
then performs greedy selection independently in each primary domain. It retains
every row with its LD status, including variants missing from the reference.
Step 7 biological rank determines selection order; its percentile is never used
as a GWAS p-value. The current Step 7 snapshot provides no coordinate/build
metadata, so build compatibility cannot be confirmed from this table alone.

Percentile ranking does not identify independent loci or produce PRS weights.
[Step 9](final_candidate_panel.md) assembles only Step 8 LD-retained SNPs into the
high-confidence candidate panel and keeps every excluded or unresolved SNP in a
full audit. Reference resolution, cross-domain LD redundancy and effect-allele /
effect-size harmonization remain downstream scientific work. Unphased r² selection
itself does not require fabricated effect alleles.
