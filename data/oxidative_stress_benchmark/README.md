# Oxidative-stress biomarker benchmarks

- **GGT.** Step 10 uses Pazoki et al.'s UK Biobank discovery GWAS of log10 serum
  gamma-glutamyltransferase (437,194 European-ancestry participants). The extract
  retains the harmonised GRCh38 alleles, signed effects and original file line
  for matching oxidative-stress candidates. PGS004336 uses Jung et al.'s
  LDpred2 weights from a UK Biobank training set. The discovery and benchmark
  studies may share participants. [Pazoki et al.](https://doi.org/10.1038/s41467-021-22338-2)
  · [GCST90013407](https://www.ebi.ac.uk/gwas/studies/GCST90013407)
  · [PGS004336](https://www.pgscatalog.org/score/PGS004336/)
- **LOX-1.** Step 10 uses the signed METAL `Effect` per `Allele1` from the
  SCALLOP Olink CVD-I meta-analysis. The study transformed and/or standardised
  protein measurements before association testing. The extract links each
  candidate's GRCh38 position to the source marker on GRCh37 through a unique
  UCSC chain mapping, checks the allele pair against the GRCh38 1000 Genomes
  reference, and retains the source marker, alleles and line. PGS000260 uses
  published LDpred weights derived from the same discovery data. This
  comparison measures agreement between score constructions with shared
  discovery evidence. [Folkersen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611474/)
  · [LOX-1 summary data](https://zenodo.org/records/2615265)
  · [PGS000260](https://www.pgscatalog.org/score/PGS000260/)
  · [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz)

The 39 Step 7 oxidative-stress candidates define each study score's starting
pool, including variants outside the published score. Step 10 records every
candidate's effect availability. Step 11 applies the common QC and LD rules
to each trait. The study scores use all eligible signed effects, including
effects with weak statistical evidence. All three scores for a trait use
the same variants and frozen participants. Biological weighting multiplies
the signed effect by `1 + 0.10 × supported layers` for eQTL, pQTL and skin
expression support.

For each published benchmark, the harmonised file supplies the effect allele
and Ensembl's inferred second allele. Matching checks the ID, position and
alleles against the frozen reference. The compressed `variant_audit.tsv.gz`
records every decision. Both score directions point toward higher biomarker
levels. Report Spearman correlation as agreement with the published score
in the frozen sample. A result table may show the published score's
correlation with itself as 1.000.

Run from the repository root and use a fresh output folder for each trait.

```bash
trait=ggt
pgs=PGS004336
# For LOX-1, set trait=lox1 and pgs=PGS000260.
run="results/scores/$trait"
GWAS_PIPELINE_RESULTS_DIR=results/domain_pathway_comparison \
GWAS_PIPELINE_STEP1_ASSOCIATIONS=results/01_gwas_associations.tsv \
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config "data/oxidative_stress_benchmark/${trait}_settings.json" \
  --effects-output "$run/10_effects" \
  --eligibility-config data/oxidative_stress_benchmark/eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --biological-evidence results/domain_pathway_comparison/07_domain_normalized_ranked_snps.tsv \
    results/domain_pathway_comparison/02_skin_expression_scores.tsv
python -m pipeline.pgs001897_benchmark --score-id "$pgs" \
  --standardized-input "$run/13_standardized" --output "$run/benchmarks/$pgs"
python -m pipeline.pgs001897_benchmark --summary-root results/scores
```

If no model can be scored, the Step 10 and Step 11 audits document missing
effects and other exclusions. A single SNP with positive reference variance
gives the same ranking under all three methods.
