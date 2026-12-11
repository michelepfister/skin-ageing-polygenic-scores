# Inflammation benchmarks

- **Inflammatory bowel disease.** Step 10 uses the signed per-allele log-odds
  estimates from de Lange et al. (25,042 IBD cases and 34,915 controls).
  PGS000017 uses the earlier Liu et al. GWAS for its published LDpred
  weights. Both GWAS draw on the International IBD Genetics Consortium,
  so some participants may overlap. [Discovery GWAS](https://www.ebi.ac.uk/gwas/studies/GCST004131)
  · [Published PGS](https://www.pgscatalog.org/score/PGS000017/)
- **C-reactive protein.** Step 10 uses Said et al.'s signed per-allele effect
  on natural-log serum CRP from the UK Biobank and CHARGE meta-analysis
  (575,531 people of European ancestry). PGS004335 was trained in UK Biobank,
  so participants may overlap. [Discovery GWAS](https://www.ebi.ac.uk/gwas/studies/GCST90029070)
  · [Study methods](https://doi.org/10.1038/s41467-022-29650-5)
  · [Published PGS](https://www.pgscatalog.org/score/PGS004335/)
- **IL-6 protein levels.** Step 10 uses the signed per-allele effect on
  standardised Olink IL-6 levels from the SCALLOP CVD-I pQTL meta-analysis
  (Folkersen et al. 2020). PGS000252 was built from the same meta-analysis,
  so the two scores share discovery evidence. Agreement is still low
  (Spearman ρ = 0.06), which points to the choice of SNPs rather than
  differences in the source data. [Source summary statistics](https://zenodo.org/records/2615265)
  · [Study](https://doi.org/10.1038/s42255-020-00287-2)
  · [Published PGS](https://www.pgscatalog.org/score/PGS000252/)

Each extract starts from the 28 Step 7 inflammation candidates. For IBD and
CRP it retains rows whose GWAS Catalog harmonised rsID and GRCh38 position
agree. The IL-6 source is on GRCh37, so each candidate is mapped to its unique
GRCh37 marker with the UCSC hg38ToHg19 chain and its alleles are confirmed
against 1000 Genomes GRCh38. The extracts retain the signed effect, both
alleles, strand code and original file line. The settings record the full
source file hashes. Step 11 checks reference alleles, excludes unresolved
palindromic SNPs and clumps LD within trait. These exploratory scores use all
eligible signed effects, including effects with weak statistical evidence.
Equal, GWAS and biological weighting use the same retained variants and the
same frozen samples.

| Trait | Extract rows | Candidates without an effect in the source | SNPs in the score |
| --- | --- | --- | --- |
| IBD | 25 | rs6927022, rs7224339, rs9897389 | 13 |
| CRP | 25 | rs3093664, rs6927022, rs7224339 | 12 |
| IL-6 | 27 | rs7224339 | 14 |

Step 10 records the missing candidates as `no_effect_in_discovery_source` in
`results/scores/<trait>/10_effects/effect_associations.tsv`. Step 11 then
removes SNPs that fail the reference checks or are in LD with a SNP ranked
higher in Step 7, which leaves the counts in the last column.

PGS000017 matches by unique GRCh38 position and allele pair, and also
checks the published ID where available. Its published-weight sums and audit
are calculated in chromosome batches. PGS004335 and PGS000252 use the
published IDs, positions, effect alleles and Ensembl's inferred second alleles.
The benchmarks use the same frozen samples as each trait's study scores and
the published weights of all reliably matched variants. Higher values point
toward higher IBD risk, higher CRP or higher IL-6. The summary reports
Spearman agreement with the published score in the frozen samples.

Run each trait into a fresh directory.

```bash
trait=ibd
pgs=PGS000017
# For CRP set trait=crp and pgs=PGS004335; for IL-6 set trait=il6 and pgs=PGS000252.
run="results/scores/$trait"
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config "data/inflammation_benchmark/${trait}_settings.json" \
  --effects-output "$run/10_effects" \
  --eligibility-config data/inflammation_benchmark/eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --biological-evidence results/07_domain_normalized_ranked_snps.tsv \
    results/02_skin_expression_scores.tsv
python -m pipeline.pgs001897_benchmark --score-id "$pgs" \
  --standardized-input "$run/13_standardized" --output "$run/benchmarks/$pgs"
python -m pipeline.pgs001897_benchmark --summary-root results/scores
```
