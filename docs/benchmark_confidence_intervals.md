# Benchmark confidence intervals and thesis figures

[`scripts/thesis_figures.py`](../scripts/thesis_figures.py) is a standalone
post-processing script. It reads finished pipeline outputs under `results/scores/`
and never writes there; the pipeline itself is unchanged. It adds 95% confidence
intervals to the published-PGS benchmark summary and draws two summary figures.

```bash
python scripts/thesis_figures.py            # writes results/thesis_figures/
python scripts/thesis_figures.py --replace  # regenerate after a new rescore
```

The script refuses to write into an existing directory unless `--replace` is
given, and `--replace` only replaces a directory that this script created (it
checks `manifest.json`). Outputs are staged in a temporary directory and moved
into place only after every check has passed.

## Outputs (`results/thesis_figures/`)

| File | Content |
|---|---|
| `benchmark_summary_ci.tsv` | Every column of `results/scores/benchmark_summary.tsv`, copied verbatim, plus the interval and SNP-count columns below |
| `benchmark_agreement_forest.pdf/.png` | Spearman ρ with 95% CI for each trait, domain and weighting method, sorted by the weighted ρ |
| `snp_selection_funnel.pdf/.png` | SNPs per score through Steps 10–11: prioritised candidates in the domain, verified GWAS effect, passed allele and genotype checks, retained after LD clumping |
| `manifest.json` | Parameters, seed, software versions, SHA-256 of every input read and every output written |

PDFs embed TrueType text (editable in Illustrator or Inkscape); the PNGs are
300 dpi for Word.

### Added columns

| Column | Meaning |
|---|---|
| `rho_ci_low`, `rho_ci_high` | 95% CI for `spearman_rho` (Fisher z, Bonett–Wright variance; primary interval) |
| `rho_ci_method` | Name of that method |
| `rho_bootstrap_ci_low`, `rho_bootstrap_ci_high` | 95% percentile-bootstrap CI for `spearman_rho` (sensitivity check) |
| `delta_vs_weighted` | ρ of this method minus ρ of the weighted method on the same trait and domain (blank for weighted rows) |
| `delta_ci_low`, `delta_ci_high`, `delta_ci_method` | 95% paired-bootstrap CI for that difference |
| `candidates`, `verified`, `qc_passing` | SNP counts from the Step 13 `snp_selection_counts.tsv` |

`retained_snps` is the one original column that may change: the pipeline leaves
it blank for the skin-colour benchmark and for biological rows that come from the
separate biological Step 13 run. The script fills those blanks from Step 11's
retained count for the same model and checks that every non-blank value agrees.

## How the intervals are calculated

All metrics are computed from the per-person scores in each benchmark's
`individual_scores.tsv` (n = 525 EUR founders). Before any interval is
calculated, the script recomputes every ρ and stops if it differs from the
pipeline value by more than 1e-12, so the intervals describe exactly the
reported estimates. Biological scores that live in a separate Step 13 run are
oriented by matching that run's weighted scores to the benchmark's weighted
column.

### Spearman ρ: Fisher z with the Bonett–Wright variance (primary)

Spearman's ρ is the Pearson correlation of average ranks (ties share their
mean rank), as in the pipeline. Its sampling distribution is skewed near ±1, so
the interval is built on the Fisher scale and transformed back:

    z  = atanh(ρ)
    SE = sqrt((1 + ρ² / 2) / (n − 3))           Bonett & Wright (2000)
    CI = tanh(z ± 1.959964 · SE)

The Bonett–Wright variance is the recommended correction for Spearman's ρ. It is
slightly larger than the Pearson variance 1 / (n − 3), which would give
intervals that are too narrow for rank correlations. The resulting intervals
are asymmetric around ρ, as they should be.

### Spearman ρ: percentile bootstrap (sensitivity)

As a check that makes no distributional assumption, individuals are resampled
with replacement (B = 10,000, seed 20261207). Each resample is re-ranked before
ρ is computed, and the 2.5th and 97.5th percentiles form the interval. In the
current results the bootstrap and Bonett–Wright limits differ by at most 0.006,
so the conclusions do not depend on the method.

### Difference between methods: paired percentile bootstrap

The weighted, equal-weight and biological scores are compared on the same 525
people against the same published score, so their correlations are dependent
and two separate intervals cannot be used to judge a difference. For each
bootstrap resample, the same individuals are used for all three methods, and
ρ(method) − ρ(weighted) is calculated within the resample. The 2.5th and
97.5th percentiles of these paired differences form the interval. An interval
that excludes 0 indicates that the method agrees with the published score
better or worse than the weighted score.

When a model has a single biological multiplier for all of its SNPs, Step 13
sets the biological z-score equal to the weighted z-score. The difference is
then exactly 0 with a zero-width interval (actinic keratosis, extracellular
matrix).

### Assumptions and limitations

- **Independence.** Both methods treat the 525 founders as independent draws.
  They come from five European 1000 Genomes populations (CEU, FIN, GBR, IBS,
  TSI) and founder status does not guarantee unrelatedness, so population
  structure could inflate both scores' agreement and make the intervals
  slightly too narrow.
- **Sampling only.** The intervals reflect which 525 people were sampled. They
  do not include uncertainty in the GWAS effect sizes used as weights or in the
  published PGS weights.
- **No multiple-comparison adjustment.** There are 10 trait/domain comparisons
  with three methods each. The intervals are per comparison; for a family-wise
  view, a Bonferroni-style 99.5% interval (10 comparisons) would be wider.
- **Agreement, not prediction.** ρ measures agreement with a published score in
  a reference panel without phenotypes. It is not a measure of predictive
  accuracy. The actinic keratosis effects come from FinnGen, which also
  contributed to PGS020001, so that agreement may be inflated.

## Current results

Weighted ρ with 95% CI (Bonett–Wright), and differences from weighted with
paired-bootstrap 95% CI. Generated from the rescore of the Step 3 correction
branch; rerun the script after any rescore.

| Trait | Domain | SNPs | Weighted ρ | Equal-weight ρ | Equal − weighted | Biological ρ | Biological − weighted |
|---|---|---|---|---|---|---|---|
| Ease of skin tanning | pigmentation | 8 | 0.383 (0.305 to 0.456) | 0.319 (0.238 to 0.396) | −0.064 (−0.101 to −0.028) | 0.408 (0.331 to 0.479) | +0.025 (+0.001 to +0.049) |
| Skin color | pigmentation | 14 | 0.333 (0.252 to 0.409) | 0.300 (0.219 to 0.378) | −0.033 (−0.066 to −0.001) | 0.333 (0.253 to 0.409) | +0.000 (−0.003 to +0.004) |
| C-reactive protein | inflammation | 12 | 0.173 (0.088 to 0.256) | 0.053 (−0.032 to 0.138) | −0.120 (−0.190 to −0.051) | 0.173 (0.088 to 0.256) | −0.000 (−0.003 to +0.003) |
| Actinic keratosis | genomic stability | 40 | 0.079 (−0.007 to 0.164) | 0.065 (−0.021 to 0.150) | −0.014 (−0.057 to +0.028) | 0.084 (−0.002 to 0.168) | +0.005 (−0.001 to +0.011) |
| Inflammatory bowel disease | inflammation | 13 | 0.062 (−0.023 to 0.147) | −0.015 (−0.101 to 0.070) | −0.078 (−0.150 to −0.005) | 0.066 (−0.020 to 0.150) | +0.003 (−0.005 to +0.012) |
| Gamma glutamyltransferase | oxidative stress | 19 | 0.056 (−0.029 to 0.141) | 0.032 (−0.054 to 0.117) | −0.025 (−0.089 to +0.039) | 0.056 (−0.029 to 0.141) | −0.000 (−0.005 to +0.004) |
| Aspartate aminotransferase | mitochondrial function | 10 | 0.027 (−0.059 to 0.112) | 0.051 (−0.035 to 0.136) | +0.024 (−0.030 to +0.080) | 0.027 (−0.059 to 0.112) | −0.000 (−0.001 to +0.001) |
| Hand grip strength | mitochondrial function | 9 | −0.023 (−0.108 to 0.063) | 0.035 (−0.051 to 0.120) | +0.058 (+0.001 to +0.114) | −0.018 (−0.104 to 0.068) | +0.005 (−0.002 to +0.012) |
| LOX-1 protein levels | oxidative stress | 19 | −0.023 (−0.108 to 0.063) | 0.014 (−0.071 to 0.100) | +0.037 (−0.025 to +0.100) | −0.024 (−0.109 to 0.062) | −0.000 (−0.004 to +0.003) |
| Actinic keratosis | extracellular matrix | 2 | −0.031 (−0.116 to 0.055) | −0.028 (−0.113 to 0.058) | +0.003 (−0.008 to +0.015) | −0.031 (−0.116 to 0.055) | +0.000 (+0.000 to +0.000) |

## References

- Bonett, D. G. & Wright, T. A. (2000). Sample size requirements for estimating
  Pearson, Kendall and Spearman correlations. *Psychometrika*, 65(1), 23–28.
- Fieller, E. C., Hartley, H. O. & Pearson, E. S. (1957). Tests for rank
  correlation coefficients. I. *Biometrika*, 44(3/4), 470–481.
- Efron, B. & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*.
  Chapman & Hall.
