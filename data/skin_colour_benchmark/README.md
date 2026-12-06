# GCAT skin-colour effects and PGS001897 benchmark

The discovery analysis is Farré et al. (PMID 36672889), constitutive skin colour
in 4,985 Iberian-ancestry participants. Supplementary Table S1 codes colour
from 1 (black) to 5 (very white). Table S6 lists the tested variant in
`Indep sig SNP`, the effect allele in `A1`, the ordered allele pair in
`REF` and `ALT`, and the effect estimate in `BETA`. The extract retains all
66 rows of the skin-colour section and the original workbook row numbers.
Table S6 reports selected significant variants. Candidates absent from this
table need the full study summary statistics to verify their effects. The
article describes how to request those statistics.
[Study and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC9859115/#s2-genes-14-00149)

The study settings record the workbook and extract hashes. The GRCh37 points for
the Step 10 SNVs were mapped with the UCSC hg19-to-hg38 chain (SHA-256
`5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`).
Each documented mapping checks the mapped position and ordered REF and ALT
against the local 1000 Genomes GRCh38 reference. The remapping file ties each
mapping to the verified Step 10 association. Step 11 audits any subsequent
eligibility or LD exclusions.
[UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz)

PGS001897 uses the published additive weights and the matched reference
variants across the original scoring file. Matching checks the GRCh38 position,
ID and allele pair. Palindromic pairs are excluded when the published file
provides insufficient strand information. Missing dosages are imputed from
frequencies estimated in the frozen reference IDs, including selected
nonfounders. The benchmark preserves the published darker-skin direction.
The comparison multiplies the GCAT reference-standardized scores by −1 so both
study scores also point toward darker skin.
[PGS001897](https://www.pgscatalog.org/score/PGS001897/) ·
[Author's phenotype coding](https://github.com/privefl/UKBB-PGS/blob/main/code/prepare-pheno-fields.R) ·
[UK Biobank field 1717](https://biobank.ctsu.ox.ac.uk/ukb/field.cgi?id=1717)

From the repository root, use a fresh output path. The command below uses the
Step 7 pathway-comparison run and the Step 1 ledger that supplies its
prioritisation lineage.

```bash
run=results/scores/skin_colour_pgs001897_run2
GWAS_PIPELINE_RESULTS_DIR=results/domain_pathway_comparison \
GWAS_PIPELINE_STEP1_ASSOCIATIONS=results/01_gwas_associations.tsv \
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config data/skin_colour_benchmark/gcat_skin_colour_settings.json \
  --effects-output "$run/10_effects" \
  --eligibility-config data/skin_colour_benchmark/gcat_skin_colour_eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --pgs001897-output "$run/pgs001897"
```

To benchmark an existing Step 13 checkpoint, run:

```bash
python -m pipeline.pgs001897_benchmark \
  --standardized-input "$run/13_standardized" \
  --output "$run/pgs001897_repeat"
```

`variant_audit.tsv` lists every published variant and its decision.
`individual_scores.tsv` joins the scores on frozen FID and IID.
`agreement.tsv` reports Spearman correlations with average ranks for ties.
These correlations measure agreement with the published skin-colour score in
the frozen sample.

## Ease of skin tanning

The GCAT **Ease suntan** analysis is the study's Table S1 phenotype for
4,973 participants, coded 0 (never) to 3 (strongly). The tanning extract
preserves Table S6 rows 80–104, including the original workbook row number.
Its eligibility settings use the same UCSC chain and GRCh38 allele checks
described above. The matching entries in the GWAS Catalog call the trait
**Ease of skin tanning**.
[GCAT supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC9859115/#s2-genes-14-00149)

PGS001937 uses UK Biobank field 1727 as coded, with larger values indicating
less tanning. The benchmark multiplies both standardized GCAT scores by −1
so all three rankings point toward less tanning.
[PGS001937](https://www.pgscatalog.org/score/PGS001937/) ·
[Author's phenotype coding](https://github.com/privefl/UKBB-PGS/blob/main/code/prepare-pheno-fields.R) ·
[UK Biobank response codes](https://biobank.ndph.ox.ac.uk/showcase/coding.cgi?id=100432)

To run the tanning workflow into a fresh tree from the repository root:

```bash
run=results/scores/ease_of_tanning
GWAS_PIPELINE_RESULTS_DIR=results/domain_pathway_comparison \
GWAS_PIPELINE_STEP1_ASSOCIATIONS=results/01_gwas_associations.tsv \
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config data/skin_colour_benchmark/gcat_ease_of_tanning_settings.json \
  --effects-output "$run/10_effects" \
  --eligibility-config data/skin_colour_benchmark/gcat_ease_of_tanning_eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --pgs001937-output "$run/benchmarks/PGS001937"
python -m pipeline.pgs001897_benchmark --summary-root results/scores
```

To score a benchmark on an existing standardized checkpoint, use
`python -m pipeline.pgs001897_benchmark` with `--score-id`,
`--standardized-input` and `--output`. Use
`--summary-root results/scores` as a separate command to refresh
`benchmark_summary.tsv` from completed runs. New benchmark checkpoints
preserve the individual scores, variant audit and manifest.

## Exploratory biological weighting

The optional third score multiplies each signed GWAS effect by
`1 + 0.10 × supported layers`. A positive Step 7 score counts once in each
of the eQTL, pQTL and skin-expression layers. Zero and unavailable scores
add no bonus. The Step 2 expression table identifies measured genes with
zero support separately from genes without expression data. Step 12
records layer support, multipliers and signed weights in its model
`weights.tsv` and fingerprints both input tables in its manifest.

Run Steps 12 and 13 from the frozen eligibility checkpoint. Use a new run
directory for another attempt.

```bash
for trait in skin_colour_pgs001897 ease_of_tanning; do
  run="results/scores/$trait"
  python run_pipeline.py --start-from 12 --stop-after 13 \
    --eligibility-input "$run/11_eligibility" \
    --scores-output "$run/biological/12_raw_scores" \
    --standardization-output "$run/biological/13_standardized" \
    --biological-evidence results/domain_pathway_comparison/07_domain_normalized_ranked_snps.tsv \
    results/domain_pathway_comparison/02_skin_expression_scores.tsv
done
python -m pipeline.pgs001897_benchmark --summary-root results/scores
```

Step 13 stores the biological raw score and z-score in
`individual_scores.tsv` and its Spearman agreement with ordinary weighting
in `sensitivity.tsv`. The summary rebuild checks that the biological runs
reproduce the original weighted and equal-weight scores for each participant,
aligns the direction to the published score and adds a biological row for
each trait. Agreement with a published score describes similarity of the
rankings in this sample.
