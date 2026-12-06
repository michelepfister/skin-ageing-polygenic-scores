# Actinic keratosis, AST and grip-strength benchmarks

- **Actinic keratosis.** Step 10 uses FinnGen R12 endpoint `L12_ACTINKERA` with 15,597 cases and 482,972 controls. Positive beta means higher odds per ALT allele. The initial study, `GCST90095184`, supplied p-values and allele pairs only. FinnGen also contributed to PGS020001, so the analyses may share participants. The genomic-stability and extracellular-matrix models use their own Step 7 candidates and share one PGS020001 calculation and variant audit. [FinnGen data dictionary](https://finngen.gitbook.io/documentation/r12/data-description) · [Endpoint](https://r12.risteys.finregistry.fi/endpoints/L12_ACTINKERA) · [PGS020001](https://www.pgscatalog.org/score/PGS020001/)
- **Aspartate aminotransferase (AST).** Step 10 uses Sakaue et al. `GCST90018944` because the initial harmonised file, `GCST90011899`, lacks beta estimates. The chosen GWAS combines UK Biobank and Biobank Japan. Positive beta points toward higher blood AST on the analysed scale. The Catalog lists All of Us for training and evaluation of PGS004721. Cohort overlap through its input scores is unknown. [Discovery GWAS](https://www.ebi.ac.uk/gwas/studies/GCST90018944) · [PGS004721](https://www.pgscatalog.org/score/PGS004721/)
- **Mean grip strength across both hands.** Step 10 uses Schoeler et al. `GCST90565845`, a baseline GWAS with 404,112 UK Biobank participants. Page 3 of the supplement confirms that the trait is the mean of the right and left hand measurements. Positive beta points toward stronger grip in the source. The benchmark reverses the reported study and published scores so higher values correspond to weaker grip and retains the original published sum. Both GWAS and published score draw on UK Biobank, so participants may overlap. [Discovery GWAS](https://www.ebi.ac.uk/gwas/studies/GCST90565845) · [Study methods and supplement](https://link.springer.com/article/10.1038/s41467-025-59383-0#Sec12) · [PGS002143](https://www.pgscatalog.org/score/PGS002143/)

The GWAS extracts keep the effect allele, other allele, signed beta and original data-row number for rows matching a Step 7 candidate by rsID and GRCh38 position in the comparison's primary domain. Step 11 checks the genotype reference, filters correlated SNPs, and freezes the same loci and participants for all three weighting methods. The published benchmark uses all reliably matched variants and runs on those same participants.

Run from the repository root with a fresh output directory.

| Trait setting | Published PGS |
|---|---|
| `actinic_keratosis` | `PGS020001` for both domains |
| `ast` | `PGS004721` |
| `hand_grip_strength` | `PGS002143` |

```bash
trait=actinic_keratosis
pgs=PGS020001
run="results/scores/$trait"
GWAS_PIPELINE_RESULTS_DIR=results/domain_pathway_comparison \
GWAS_PIPELINE_STEP1_ASSOCIATIONS=results/01_gwas_associations.tsv \
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config "data/ageing_domain_benchmarks/${trait}_settings.json" \
  --effects-output "$run/10_effects" \
  --eligibility-config data/inflammation_benchmark/eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --biological-evidence results/domain_pathway_comparison/07_domain_normalized_ranked_snps.tsv \
    results/domain_pathway_comparison/02_skin_expression_scores.tsv
python -m pipeline.pgs001897_benchmark --score-id "$pgs" \
  --standardized-input "$run/13_standardized" --output "$run/benchmarks/$pgs"
python -m pipeline.pgs001897_benchmark --summary-root results/scores
```

Read the Spearman agreement results in [the shared summary](../../results/scores/benchmark_summary.tsv). Each comparison refers to its named trait in the frozen 1000 Genomes sample.
