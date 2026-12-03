# Implementation plan: paired weighted and direction-preserving genetic scores

Review date: 19 November 2026. Reviewed checkout: `2942549`.
Second review: corrected and expanded after independent code, data and scoring checks.
Status: Phases A–D are implemented. Phase B has completed the discovery scan
and awaits a study choice. Phases C and D have been verified on synthetic data.
Phase E is proposed.

The requested comparison is feasible after the integration and data requirements
below are met. For each defined phenotype, calculate a weighted score and a
direction-preserving equal-weight score from one frozen SNP set and one frozen
1000 Genomes sample set. Standardise the two resulting individual-level scores
separately in the same reference individuals.

The current multi-domain candidate panel cannot yet supply one interpretable
skin-aging score: its associations describe different phenotypes, measurement
scales, and models. The initial implementation should produce phenotype-specific
score pairs grouped under the eight primary domains. For the prediction analysis,
start with the domain-labelled candidates before biological LD clumping (269 in
the reviewed snapshot). For each trait, verify GWAS effects and genotype eligibility
first. Within each primary domain, give the highest biologically ranked eligible
SNP first choice during LD clumping. Use the retained SNPs for both scores.
Step 9's 146 retained SNPs describe the biological panel.
Its counts and effect-availability audit below do not establish prediction coverage.

## 1. Findings from the complete pipeline review

This section describes the pipeline before the Phase A repairs. See the Phase A
verification below for the implementation results.

### Code and data flow

| Component                                                                                                                                                                             | Current behaviour and implication                                                                                                                                                                                                                                                                                                           | Planned action                                                                                                                                                                                                                |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [Runner](../run_pipeline.py), [configuration](../pipeline/config.py)                                                                                                                    | The runner still imports the absent `pipeline.final_score`, exposes only Steps 1–7, and uses old Step 6/7 paths. Configuration defines `FINAL_SCORE_WEIGHTS`, while the available scorer expects `SNP_PRIORITY_SCORE_WEIGHTS`. LD and Step 9 constants are missing. README claims about runnable Steps 6–9 exceed the current code. | Restore one consistent runnable baseline before adding scoring stages.                                                                                                                                                        |
| [Step 1](../pipeline/filter_gwas_catalog.py)                                                                                                                                           | Omits effect/context fields and removes alternative associations through minimum-p-value deduplication. Float p-value keys underflow; ties and domain-tag order depend on input order. Multi-rsID records are expanded to SNP rows.                                                                                                         | Capture a ledger inside Step 1 before either deduplication, use Decimal keys and deterministic tie rules, and select score effects separately. Never assign one haplotype/interaction effect to every expanded SNP.           |
| [Step 2](../pipeline/skin_expression.py)                                                                                                                                               | Gene-level skin expression evidence.                                                                                                                                                                                                                                                                                                        | Keep as biological evidence; it supplies neither phenotype effect direction nor individual dosage.                                                                                                                            |
| [Step 3](../pipeline/eQTL_pQTL.py)                                                                                                                                                     | The SNP backbone retains selected annotations but drops Step 1 phenotype, study, coordinates and risk-allele fields. QTL matching retains p-values/counts rather than GWAS effects.                                                                                                                                                         | Preserve incoming SNP annotations and link to the separate effect ledger. Molecular effects remain evidence for their own traits.                                                                                             |
| [Steps 4](../pipeline/literature_evidence.py) and [5](../pipeline/pathway_evidence.py), with [PubMed](../pipeline/pubmed_client.py) and [UniProt](../pipeline/uniprot_mapping.py) helpers | Gene-level evidence with cached external lookups. Failed requests are cached as zero hits or no mapping; runner `--no-cache` does not reach Step 5. The pathway heuristic still favours redox biology.                                                                                                                                    | Freeze existing evidence for panel scoring; distinguish collection failures from confirmed zero evidence when rebuilding upstream results, and propagate cache policy. Record inherited selection biases.                     |
| [Step 6](../pipeline/snp_priority_score.py)                                                                                                                                            | Preserves the Step 3 backbone and calculates a biological evidence score, but its weight constant is absent.                                                                                                                                                                                                                                | Repair configuration. Keep `SNP_PRIORITY_SCORE` as the basis for within-domain selection rank, separate from GWAS coefficients.                                                                                             |
| [Step 7](../pipeline/domain_ranking.py)                                                                                                                                                | Imports the missing scorer, defaults to `FINAL_SCORE`, and reindexes to a fixed schema, which can discard annotations. This disagrees with its tests and the committed snapshots.                                                                                                                                                         | Rank `SNP_PRIORITY_SCORE`, preserve all source columns, and restore deterministic ordering, validation and documented missing/tie rules. Its SNP percentiles are unrelated to standardisation of individual genetic scores. |
| [Step 8](../pipeline/ld_clumping.py)                                                                                                                                                   | Uses reference rsIDs and founder LD, selecting independently within primary domains. Missing, duplicate-ID and unevaluable variants are audited. It does not validate GWAS effect alleles or establish cross-domain independence.                                                                                                           | Restore configuration/integration; reuse reference validation and provenance patterns. Audit residual LD in each score's eligible set without silently changing panel membership.                                             |
| [Step 9](../pipeline/final_candidate_panel.py)                                                                                                                                         | Includes Step 8 retained variants and audits the rest, but is not wired into the runner. It validates LD thresholds/window against current global settings rather than the actual upstream run.                                                                                                                                             | Integrate it, bind validation to a verified Step 8 manifest, and publish its included panel for biological prioritisation. Step 10 reads the full pre-clumping candidates for prediction.                                     |
| [Reference preparation](<../European%20GRCh38%20reference%20panel/prepare_1000G_EUR.sh>) and [provenance](<../European%20GRCh38%20reference%20panel/output/README.md>)                  | EUR selection preserves relatives and all variant types. The local panel has 633 people, including 525 pedigree founders.                                                                                                                                                                                                                   | Select score/reference individuals explicitly; do not rely on different PLINK commands having identical sample defaults.                                                                                                      |
| [Exploratory audit](../exploratory/PRS_terms.py), [summary extraction](../exploratory/headers_check.py), [PRS placeholder](../exploratory/PRS_calculation.py)                            | The audit inspects candidate inputs but certifies no signed GWAS weights or decoded individual dosages. The summary CSV can combine raw effects as text. PRS calculation is a placeholder.                                                                                                                                                  | Reuse audit concepts, not unvalidated parser conclusions or the flattened summary CSV, as production scoring inputs.                                                                                                          |
| [Existing tests](../tests/) and [CI](../.github/workflows/ci.yml)                                                                                                                       | Tests already specify preservation, deterministic ranking, LD audits and Step 9 integration. Several cannot collect against the current checkout.                                                                                                                                                                                           | Restore existing tests first, then add scientific and integration checks for paired scores.                                                                                                                                   |

Steps 2, 4 and 5 branch from Step 1; Step 3 supplies the SNP rows consumed by
Step 6. Therefore, preserving effect metadata only in Step 1 or adding columns
only to Step 9 would leave gaps in lineage. Use stable association identifiers
and a separate ledger, while also fixing annotation preservation in Steps 3/7.

### Current local snapshot: measured evidence

- Steps 1, 3, 6, 7 and 8 each contain 269 unique SNPs. Step 9 includes 146;
  86 are LD-excluded and 37 unresolved (18 missing, 12 ambiguous, 7 unevaluable).
- Joining the 146 panel SNPs back to their Step 1 associations yields **49 exact
  phenotype labels and 42 distinct PMID/study-title combinations**. These are
  not 49 interchangeable definitions of skin aging, nor necessarily 42 independent
  cohorts. Biological domains do not resolve these differences.
- A complete scan of 1,142,122 raw Catalog rows recovered all 146 exact selected
  associations, matching SNP, phenotype, PMID, study title, candidate allele and
  p-value. **130/146** have a finite numeric `OR or BETA`; **126/146** have both a
  numeric value and increase/decrease text. These counts describe candidates,
  not validated signed coefficients. Allowing any phenotype/study would find
  numeric values for 139 SNPs, which illustrates why rsID-only effect recovery
  would change the scientific question.
- Two retained SNPs have the selected phenotype `Skin aging (microtopography measurement)`: `rs35096708` and `rs4268748`. Their raw values are `0.1184` and
  `0.1293`, both labelled `unit decrease`. This is a concrete direction-verification
  case, not permission to treat the positive stored numbers as positive betas.
  Their PMID is `28502801`; phenotype coding and allele orientation need review.
- The existing reference-matching audit classifies the 146 included loci as
  **123 non-palindromic autosomal biallelic SNVs, 17 palindromic autosomal SNVs,
  and 6 autosomal non-SNV records**. This corrects the first plan's 116/26/4
  classification. The six non-SNVs are `rs17879749`, `rs149579663`, `rs574093309`,
  `rs2067350`, `rs35960920`, and `rs560973795`. These are metadata counts;
  production-reference per-sample calls were not decoded during this review.
- The reference PSAM confirms 633 EUR individuals and 525 pedigree founders.
  Population totals are CEU 179, GBR 91, FIN 99, IBS 157, TSI 107. All three local
  output genotype paths resolve through relative symlinks to nonempty input
  files. The reference README's description of copied files needs updating.
  The PVAR header supports GRCh38; it does not authenticate the build of every
  historical GWAS association.
- PLINK is available as `v2.0.0-a.7.10 M1 (29 Sep 2026)`. Its installed help
  supports multiple score coefficient columns, score sums, explicit sample
  lists and loading fixed allele frequencies.

### Baseline verification and limits

The unmodified checkout was tested with the existing `.venv`:

```text
.venv/bin/python -m pytest -q
4 collection errors:
  test_domain_ranking / test_scoring_pipeline: missing pipeline.final_score
  test_ld_clumping / test_final_candidate_panel: missing LD_R2_THRESHOLD

With those four test modules excluded:
28 passed; 5 failed (missing SNP_PRIORITY_SCORE_WEIGHTS)

.venv/bin/python -m ruff check .
68 existing findings (67 in exploratory/PRS_terms.py; 1 import-order finding in run_pipeline.py)
```

The local `.venv` uses Python 3.9, below the declared Python 3.10 minimum.
Rerun baseline verification in a supported environment after repairs; these
results do not establish compatibility on supported versions. No production
pipeline rerun, new biological evidence query, full reference checksum/PGEN
validation, or production individual genetic score calculation was performed
for this plan. The second review reconfirmed the four collection errors and raw
Catalog counts. Tiny synthetic PLINK fixtures independently verified simultaneous
paired scoring and fixed-reference imputation when `I != R`. A dosage fixture
also demonstrated why hardcall missingness is insufficient: a sample with a
usable dosage but no hardcall was scored using the dosage, not imputed there.

The second review also identified these requirements missing from the first
plan: deterministic upstream association selection; actual Step 8 settings and
sample provenance flowing into Step 9; dosage-aware QC; explicit reference-set
membership; consistent allele-swap calibration; and clear separation between
resumable checkpoints, published models and later scoring batches. These are
incorporated below.

## 2. Define the comparison before implementing it

For the first comparison, a short settings table is enough. Record these four rules for each phenotype scored within a domain.

1. **Define the trait and its direction.** Name the measurement or case definition and explain what a higher score means. Use that direction for both scores.
2. **Choose the GWAS analysis before scoring.** Identify the exact study result for this trait. For each SNP, verify which allele the study counted and its signed effect on a common scale. Use the signed beta for a quantitative trait or the natural logarithm of a confirmed odds ratio for a binary trait. A reported log-odds beta is already on that scale. Leave a SNP out of both scores if its effect or allele is unclear.
3. **Change only the size of the weights.** Use the same eligible, LD-filtered SNPs, people, allele counts and missing-data rule for both scores. The weighted score uses each verified effect. The equal-weight score uses just its direction (+1 or −1 for a nonzero effect).
4. **Use one reference group.** Record which 1000 Genomes individuals form the reference. Calculate each score’s own mean and standard deviation in those same people, then use those values to standardise that score.

If no SNP qualifies for a phenotype, report that outcome and skip the score pair.

### Exact score definitions

For each model `t` (one measured trait within one primary domain), let `V_t` be the shared eligible variants, `I` the selected
1000 Genomes individuals, and `R` the fixed reference individuals. Let `d_ij` be
the dosage of the harmonised effect allele of variant `j` in individual `i`.
Initially restrict scoring to diploid autosomal biallelic SNVs.

```text
w_j = verified signed beta_j, or ln(verified OR_j)
u_j = sign(w_j)                         # +1 or -1

weighted_raw_i = sum(j in V_t) w_j * d_ij
equal_raw_i    = sum(j in V_t) u_j * d_ij

mu_k    = mean(raw_k over exactly R)
sigma_k = sqrt(sum(i in R) (raw_ki - mu_k)^2 / len(R))
z_ki    = (raw_ki - mu_k) / sigma_k       # k = weighted or equal
```

Exclude exactly zero effects (including OR = 1) from **both** sets, with an
audited reason, so every included equal-weight coefficient has magnitude 1.
Missing, rounded-to-zero or uncertain direction is not a positive effect.

Fit `mu_weighted/sigma_weighted` and `mu_equal/sigma_equal` separately, using
population SD (`ddof=0`). Require at least two reference individuals and positive,
finite SD for both scores. Use stable centring/variance calculations and a
scale-aware numerical error bound; a fixed absolute SD cutoff would wrongly
reject small-unit coefficients and contradict global-rescaling invariance.
Stop the pair for zero variance or demonstrably unreliable numerical precision.
Polymorphic SNPs can still cancel to a constant total, particularly with equal
weights. Compute empirical SD from individual totals, retaining observed LD
covariance, rather than assuming SNP independence.

The contrast changes only effect-size magnitudes. Biological rank determines
which eligible SNP gets first choice when variants are correlated. The chosen
trait's discovery p-value breaks ties in biological rank. Both scores use the same selection thresholds and
neither uses p-values, biological ranks or domain percentiles as coefficients.
Use allele dosages without genotype variance scaling. Equal weighting does not mean all coefficients
are +1 or that every SNP has equal population variance contribution.

### Proposed sample and reference policy

Default to **the same EUR pedigree founders for `I` and `R`**, starting from the
525 present before sample QC; report the actual post-QC count. This starts from
the existing founder LD policy. Derive the actual IDs from PSAM (`PAT = MAT = 0`),
validate EUR labels and uniqueness,
and persist the exact list and its hash. Founders are not guaranteed mutually
unrelated; describe the population as pedigree founders, not unrelated Europeans.

Allow an explicit alternative, such as scoring all 633 while calibrating in a
fixed founder subset. Require a nonempty **`R` subset of `I`** for model
development, with every reference ID appearing exactly once in both raw-score
columns. Unknown, duplicate or out-of-`I` reference IDs are errors. Both scores
use the same `I` and same `R`, and the report distinguishes them. Changing `R`
or the development selection/QC policy requires a new model version and
calibration. Applying a completed model to additional individuals is a new
scoring batch and reuses its calibration; it does not refit the model. A
relatedness-pruned reference also needs a specified selection method and version.

Define availability using the same representation as scoring: a valid observed
dosage in [0, 2], or a usable diploid hardcall where no dosage is stored. A missing
hardcall with a valid dosage is observed. Request dosage-aware missingness fields
explicitly (such as `nmissdosage`/`fmissdosage` in installed PLINK help); do not use
hardcall-only `--missing` defaults for this QC. [PLINK missingness documentation](https://www.cog-genomics.org/plink/2.0/basic_stats#missing).

Build one pre-scoring QC pool from the union of source-verified, structurally
harmonised variants for the requested models, before score-specific frequency
and variant-call-rate filters. Persist that pool and reject an empty pool. Run
sample QC once on this pool, then freeze `I` and `R` before final variant QC.
Proposed configurable starting thresholds are sample call rate >= 95% and
variant call rate >= 98% in both `I` and `R`; record
counts and review suitability before the first production run. Recompute variant
QC after sample exclusions. Apply exclusions to both scores together, never
drop different individuals after viewing the two score distributions. Within
one multi-phenotype run, retain the same frozen `I` and `R` across models. Retain
the original Step 8 LD sample list separately: sample QC may make final `R`
smaller than the LD population, even when both began with 525 founders.

For remaining missing diploid calls, use `2 * effect_allele_frequency_in_R`,
estimated from observed calls in exactly `R` and frozen for both calculations.
Reject variants with no calls or no variation in `R`. Record each individual's
observed/imputed count per model. Shared-pool sample QC can retain a person
missing every locus of a small model: flag both outputs `fully_imputed` in that
case, retaining the shared individual set, and do not present its near-zero
z-score as observed evidence of average genetic propensity. With `I != R`,
prevent founder-only defaults from silently redefining a deliberately different
frequency reference. PLINK can load a fixed
frequency report with `--read-freq`; require complete coverage and use
`--error-on-freq-calc` to prohibit fallback estimation during scoring. Generate
frequencies in a separate command using exactly `R`, explicitly including its
nonfounders if that reference policy is selected. Validate frequency alleles,
finite values in [0, 1], and observed sample/allele counts.
[PLINK frequency input documentation](https://www.cog-genomics.org/plink/2.0/input#freq).

## 3. Implementation sequence and completion gates

### Phase A — Restore the existing Steps 1–9

Files: `run_pipeline.py`, `pipeline/config.py`, `pipeline/filter_gwas_catalog.py`,
`pipeline/eQTL_pQTL.py`, `pipeline/domain_ranking.py`, LD/panel modules and affected
readers, documentation and tests.

1. Replace stale `final_score` imports/calls with the existing SNP priority scorer;
   make biological weight names and Step 6/7 paths consistent throughout.
2. Restore LD executable/reference/build/window/threshold/intermediate constants
   and Step 8/9 output/report paths, including environment overrides.
3. Wire Step 8/9 into runner dispatch, CLI ranges and default stop step 9.
4. Repair Step 7's score default, numeric validation, complete column preservation,
   missing/tie behaviour and deterministic ordering to satisfy its existing tests.
5. Preserve Step 1 metadata through Step 3 without multiplying SNP rows. Keep
   numeric parsing separate from original text fields. At each SNP-backbone read,
   including the runner and standalone Steps 6/7, use `dtype=str` and
   `keep_default_na=False`; explicitly parse numeric copies and blank score values
   so literal `NA` annotations and extreme p-values survive Steps 1–9.
6. Use finite Decimal p-value selection keys in Step 1, with an explicit invalid/
   missing-value policy and deterministic semantic association tie-breaks, then
   a configured domain priority. Canonicalise `DOMAIN_TAGS` order and final SNP
   output order. Never use raw row position as a scientific selection tie-breaker.
   Test `1e-350` versus `1e-450`, exact ties, invalid tokens and reordered domains.
7. Add a Step 1 sidecar ledger output/configuration and capture matched source
   associations before per-domain and cross-domain deduplication. Merge repeated
   domain matches into ledger tags without losing their association identities.
   Step 10 consumes this ledger; it cannot undo a destructive Step 1 deduplication
   unless the original source is rescanned.
8. Bind Step 9 to the source Step 8 run's actual r² threshold/window, reference
   fingerprints and LD sample IDs. Verify the panel input hash against that
   manifest, rather than revalidating historical clumps using unrelated current
   configuration. Hash the same Step 8 input snapshot that is parsed, and record
   real reference content fingerprints, not just file sizes. Record declared
   versus established genome-build evidence without claiming that preserving
   coordinates alone has verified a GWAS build.

For full upstream evidence reruns, also record source-file completeness and
request success/failure separately from zero evidence. Missing QTL files and
failed PubMed/UniProt requests currently become absent support, and failures can
be cached. Propagate `--no-cache` into Step 5. Resolve the Step 3 mismatch between
the documented bonus for significant support in multiple tissues and the current
counting of all tissue matches, including nonsignificant ones, with a regression
test and versioned methodological decision. These upstream changes are separate
from scoring an already frozen panel and must not silently alter its membership.

Gate: existing tests and lint pass under supported Python; runner and standalone
CLIs load successfully; offline Steps 6–9 work with their required local inputs.
Preserve existing biological formulas and LD/panel policies unless an explicitly
documented/versioned correction is required. Snapshot counts are regression
evidence, not selection rules. Any legitimate changed result
must be explained rather than forced to match the stored counts.

#### Phase A verification

- Python 3.13 reproduced the four baseline collection errors. The repaired
  pipeline passed the full test suite, Ruff checks and all CLI help checks.
- The local GWAS Catalog run yielded 409 associations in the ledger and the
  same 269 candidate SNPs. Exact p-value comparison changed the selected
  association for `rs36209093` from `4E-823` to `2E-903`. The tie-break for
  `rs560973795` selected the `Skin color` record at the same p-value (`2E-11`).
- The offline Steps 6–9 run used the refreshed Step 1 annotations, the saved
  evidence tables and all 525 reference pedigree founders. Its 269 decisions
  matched the historical snapshot: 146
  included, 86 LD-excluded and 37 unresolved. A full evidence refresh would
  rebuild Steps 2–5 from their source data.
- The Step 3 bonus rule is recorded as `nominal-p-lt-0.05-v1`. It counts each
  distinct tissue with a matched nominal p-value below 0.05. Comparing both
  rules on the local GTEx inputs yielded the same eQTL scores for these candidates.
- Start Phase B by choosing a target phenotype and the discovery analysis to
  use for effect verification.

### Optional panel revision — Apply the same pathway criteria across all eight domains

When rebuilding the candidate panel, revise the Step 2.4b categories in
`pipeline/config.py`. Award 3 points when a Reactome pathway directly describes
a specific mechanism in any of the eight domains and 2 points for broader
support. Review actual pathway names against this rule. For example, consider
glutathione recycling, collagen formation and nucleotide excision repair as
possible direct matches in their respective domains. Update the reported
reasons and assess the curated `GSR` exception using the same criteria.

Run the original and revised rules on the same Reactome release, gene mappings
and candidate SNPs. Hold other evidence, LD settings and reference individuals
fixed. Report changes in pathway scores, SNP ranks and final panel membership
by domain. Save the revised panel as a new version. If assessing the impact on prediction models, repeat trait-specific selection
with the revised ranks and the same eligible candidates, LD settings and reference
people. Report which retained SNPs change. Each paired model uses one frozen
ranking version. A change in membership alone does not establish better prediction.

### Phase B — Recover and curate phenotype-specific effects

Module: `pipeline/gwas_effects.py` (Step 10).

The discovery run scanned the full local Catalog against the 269 Step 7
candidates and linked every candidate to its Step 1 association. The
[coverage table](../results/scores/phase_b_discovery/catalog_coverage.tsv)
groups matches by exact Catalog trait, PMID, study title and initial sample
description. Its numeric counts describe raw Catalog records for single SNPs.
The perceived-age study is deferred. The discovery analysis choice is pending.
To refresh the Catalog coverage report while choosing a study, run Step 10
on its own. This uses the local GWAS Catalog and Step 7 candidate list.

```bash
python run_pipeline.py --start-from 10 --stop-after 10 \
  --effects-output results/scores/catalog_coverage_refresh
```

Set `SCORE_CONFIG` to the path of your reviewed study settings JSON.
To run curation after choosing the analysis, point the runner at the two
frozen discovery inputs and a JSON file that describes the reviewed source.

```bash
GWAS_PIPELINE_RESULTS_DIR=results/scores/phase_b_discovery/inputs \
  python run_pipeline.py --start-from 10 --stop-after 10 \
  --score-config "${SCORE_CONFIG:?Set SCORE_CONFIG to your study settings JSON}" --effects-output results/scores/model_v1
```

The JSON identifies `analysis_id`, `phenotype`, `higher_phenotype_means`,
`ancestry`, `build` (GRCh37 or GRCh38), `units`, `model`
(`additive_per_allele`), `effect_type` (`signed_beta`, `log_odds_beta`, or
`odds_ratio`), `source_file` (relative to the JSON), `source_sha256`,
`source_url`, and `verification_evidence`. The evidence should locate the
methods, metadata or table that establishes the exact analysis, coordinates,
dosage allele, signed effect and outcome coding. A manually transcribed source
should identify its original table and region in the verification evidence.
An optional `catalog_match` maps the four exact coverage columns
`DISEASE/TRAIT`, `PUBMEDID`, `STUDY` and `INITIAL SAMPLE SIZE` to their
values, which retains those Catalog records in the model audit.

Use a TSV or TSV.gz with `rsid`, `chromosome`, `base_pair_location`,
`effect_allele`, `other_allele`, `p_value`, and either `beta` or `odds_ratio`.
Logistic effects use `log_odds` units. The output includes
`verified_effects.tsv`, `effect_associations.tsv`, and `effect_manifest.json`
with verified SNP counts by primary domain. Missing and conflicting effects
get explicit audit reasons. Coordinate and allele checks here concern the
chosen GWAS source. Phase C aligns these records to the reference genotypes.

1. Use the pre-deduplication Step 1 ledger to preserve selection provenance.
   That ledger contains only domain-filtered associations, not the complete
   effect universe. On future runs and historical snapshots alike, discover
   the chosen discovery GWAS effects for every SNP in the frozen, domain-labelled Step 7 output from suitable summary
   statistics or a targeted complete-source scan independently of Step 1's
   gene/keyword and minimum-p-value filtering. Then validate the full association,
   build and allele identity; an rsID hit only identifies a candidate record.
   For historical snapshots, also recover the original selected associations by
   their full context. Preserve every relevant alternative and both selection
   and effect-source lineage without changing Step 9 membership.
2. Assign a stable association ID based on source hash, record identity and
   source row. Retain original SNP list, study/analysis context, trait, p-value,
   raw effect, CI/direction/units text, candidate allele and frequency. Add
   confirmed EA/OA, signed effect type/value, build, ancestry and verification
   evidence as separate curated fields. Record GCST/analysis IDs when available.
   Separate source-record IDs (hash and row, for provenance) from normalised
   scientific association keys (for selection and duplicate/conflict detection).
   Reordering source records changes provenance hashes but must not change the
   selected scientific associations. Audit malformed/skipped source records and
   require essential columns rather than silently inventing missing values.
3. Prefer suitable phenotype-specific harmonised summary statistics/original
   study data when Catalog metadata are insufficient. Explicitly document any
   chosen association that differs from Step 1's prioritisation association;
   retain both identities. Do not join effects to a panel using rsID alone.
4. Validate effect type, finite values, OR > 0, per-allele additive interpretation,
   phenotype direction, units, ancestry and model compatibility. Quarantine
   unresolved or contradictory records. Require verification references for
   interpreting textual decreases or other unsigned magnitudes.
5. Select one verified effect per phenotype/model/variant using configuration,
   independently of downstream score results. Keep all rejected alternatives
   and reasons. Preserve source metadata for a later rerun.

Gate: each selected coefficient has one traceable, scientifically compatible
association and confirmed allele orientation; incomplete models remain audited.
The scoring inputs should follow the explicit trait/build/allele/weight structure
used by the [PGS Catalog scoring-file schema](https://www.pgscatalog.org/downloads/#dl_ftp_scoring).

### Phase C — Freeze samples, harmonise variants and establish shared eligibility

Modules: `pipeline/reference_samples.py`, `pipeline/score_eligibility.py` (Step 11).

After Step 10 has curated a study, run Step 11 against the **same Step 7
snapshot** that Step 10 used:

```bash
GWAS_PIPELINE_RESULTS_DIR=results/scores/phase_b_discovery/inputs \
  python run_pipeline.py --start-from 11 --stop-after 11 \
  --effects-input results/scores/model_v1 \
  --eligibility-output results/scores/model_v1_eligibility
```

Repeat `--effects-input` for multiple curated analyses. The standalone
`python -m pipeline.score_eligibility` accepts the same options and an explicit
`--candidates` path. A run that includes Steps 10 and 11 passes its
`--effects-output` directory directly to Step 11.

The default uses the configured 1000 Genomes PGEN reference and its EUR
pedigree founders for both sample sets. An optional `--eligibility-config` JSON
can specify `reference_prefix`, `reference_build`, `scoring_samples`,
`reference_samples`, `sample_call_rate`, `variant_call_rate`, `ld_r2`,
`ld_window_kb`, `domains` and `harmonisation`. Paths in that JSON are relative
to the JSON file. Sample lists are tables with an `IID` header and a `FID`
column when the reference uses family IDs. Supply both lists to use explicit
scoring and reference populations. The reference subset must be present in the
scoring set. The default call-rate thresholds are 0.95 and 0.98, respectively.
Step 11 uses the configured LD cutoff and window (defaults 0.2 and 500 kb).

PLINK exports the observed dosages (or hardcalls when dosage is absent).
Step 11 checks the exported alleles and sample IDs and calculates pairwise
unphased dosage r² over jointly observed calls in the final reference set.
If a candidate's LD with a retained SNP in the same model cannot be evaluated,
the lower-priority candidate is excluded unless it already has a measured
clumping edge. The residual LD audit covers in-window pairs within each
analysis, including across domains.

Use the optional `harmonisation` TSV for verified remaps or strand evidence.
Its columns are `analysis_id`, `SNP`, `scientific_key` (from Step 10),
`target_build`, `chromosome`, `position`, `effect_allele`, `other_allele` and
`verification_evidence`. Supply reviewed target coordinates and forward strand
alleles. Phase C matches them against the reference while preserving the
identity of the counted allele and the effect sign.

The output contains one shared table per eligible model, linked from
`model_summary.tsv`, and a combined `eligible_variants.tsv`. The sample lists,
frozen `reference_frequencies.afreq`, and candidate and sample audits travel
with the checkpoint. `upstream_manifest.json` records inputs, settings,
file fingerprints, counts and status. Empty models are reported with no
variant table. An empty QC pool or an insufficient reference sample set yields
an audited checkpoint without eligible models.

1. Validate the requested initial sample lists against the reference. Record sample
   identity as FID/IID where present, with explicit handling of IID-only PSAMs.
   Require the reference list to be a subset of the scoring list. Do not rely
   on genotype-file order for joins. Final sample QC/freezing follows structural
   harmonisation in items 2–5; final variant QC and frequency estimation follow it.
2. Start from those pre-clumping candidates and their Step 10 trait-specific records. Match effects and reference records on
   verified build, chromosome, position and allele identity. Normalise chromosome
   names and use a canonical `build:chrom:position:REF:ALT` key alongside rsID.
   Stream the large PVAR once for the candidate pool and reuse the small subset.
3. Establish the historical GWAS build from source metadata. Coordinate agreement
   or today's Catalog build documentation alone does not prove an older file's
   build. Require documented liftover/remapping and allele revalidation when needed.
4. Count the harmonised forward-strand effect allele, whether it is REF or ALT.
   Reverse-complementing both labels does not change effect sign. If deliberately
   changing the counted allele to the other allele, negate both coefficients and
   transform dosage and imputation frequency consistently (`2 - d`, `1 - p`).
   Recompute or transform the reference means as well; using the old mean with
   the swapped raw score is incorrect. For swapped loci, the new mean is the old
   mean minus twice the sum of their original coefficients, separately for each
   score; SD is unchanged. Log every transformation and update representation hashes.
5. Initially exclude unresolved A/T and C/G strand ambiguity, indels,
   multiallelic sites, haplotypes/interactions, duplicate reference identities and
   non-autosomal loci. A palindromic SNV may enter only with explicit reliable
   strand/allele evidence; matching a letter or using frequency alone is
   insufficient. Indel/multiallelic/ploidy support can be a later tested extension.
6. Form the common union QC pool, apply sample QC once and freeze final `I`/`R`.
   Apply variant QC in those frozen sets, then estimate reference frequencies
   and apply the missing-call policy. Exclude no-call/monomorphic loci
   and unverified effects from both scores; do not fill missing effect sizes with
   1, infer signs from QTLs, or replace missing SNPs with undeclared proxies.
7. For each trait and primary domain, clump only the variants that passed effect,
   allele and genotype checks. Use LD from the explicitly selected individuals
   in `R`, recording actual IDs, r² cutoff, window and LD measure. Verify the LD
   engine uses those IDs, including nonfounders if selected. If LD cannot be
   evaluated, record the affected variant and reason before freezing membership.
   Process eligible SNPs in Step 7 biological rank order within the primary
   domain (rank 1 first). Retain the next available SNP and clump its remaining
   eligible neighbours that meet the LD rule. A lower rank alone never excludes
   an otherwise eligible SNP. Preserve Step 7's missing-score policy.
   For equal ranks, prefer the smaller valid p-value from the exact discovery
   analysis that supplied the effect. Parse it without underflow. Place missing
   or unusable p-values last within a tie and audit them. For equal or jointly
   unavailable p-values, use ascending canonical variant key. A missing
   tie-break p-value alone does not disqualify a verified effect. Record each
   clumped SNP, its retained neighbour and the ordering fields for both.
8. Freeze the retained set once for both scores. Report candidate, verified,
   QC-passing and retained counts for every requested trait/domain, including
   empty sets. Audit residual LD across retained variants for the same trait,
   including pairs in different domains. Record the sample and window scope.
   Before combining models, also report shared variants across traits, cross-domain
   LD and correlations between individual scores. Any combined predictor needs
   a defined outcome and its own validation.

Gate: one immutable table per model contains the eligible variant, counted allele,
selected association, `weighted_weight`, and `equal_weight`. Assert unique keys,
`equal_weight = sign(weighted_weight)`, finite nonzero weights, and exact shared
membership. Produce a reasoned audit for every candidate SNP, including exclusions.
An empty eligible set stops the pair; a one-SNP pair is allowed but flagged as
uninformative for magnitude sensitivity after separate standardisation.

### Phase D — Calculate both raw scores together

Module `pipeline/paired_scores.py` (Step 12).

Run Step 12 from a frozen Step 11 checkpoint once it contains an eligible model.

```bash
python run_pipeline.py --start-from 12 --stop-after 12 \
  --eligibility-input results/scores/model_v1_eligibility \
  --scores-output results/scores/model_v1_raw
```

The standalone command `python -m pipeline.paired_scores` accepts the same two
directory arguments. A run that includes Steps 11 and 12 passes the preceding
`--eligibility-output` to Step 12 directly.

The new directory contains `individual_scores.tsv` with both raw sums and shared
coverage on each row, plus `model_summary.tsv`, the frozen sample and frequency
files, and per-model PLINK inputs and outputs. The manifest records the verified
input and output fingerprints, PLINK version, commands and run status.
An empty model is marked `skipped_empty`. If all models are empty, Step 12
writes the summary and exits with an error. If PLINK's output fails verification,
the directory contains failure diagnostics and logs.

Use one PLINK scoring table with columns
`ID COUNTED_ALLELE WEIGHTED_WEIGHT EQUAL_WEIGHT` and process both coefficient
columns in the same command. Apply the frozen sample/variant lists and reference
frequency report. Request score **sums** and a used-variant list; compare that
list and output sample IDs exactly with the manifests. Any missing variant,
allele mismatch, duplicate or silently skipped record fails the pair.

PLINK supports multiple coefficients via `--score-col-nums`; its default output
is an allele-observation average, so explicitly request `scoresums`. Do not use
`variance-standardize`: it scales individual variant dosages rather than each
completed score. [PLINK linear scoring documentation](https://www.cog-genomics.org/plink/2.0/score).

Step 12 checks supported PLINK flags and reads named output fields, including
FID/IID and both `_SUM` columns. It uses the sample missingness report's
`MISSING_DOSAGE_CT` and `OBS_CT` to reconcile
`observed_loci + imputed_loci = len(V_t)` for every individual. The synthetic
tests cover hardcalls, a valid dosage with a missing hardcall, and imputation
from a reference group that differs from the group receiving scores.

Gate: both raw scores exist for exactly `I`, use exactly `V_t`, and agree with
an independent hand-calculated fixture including negative effects and missing calls.

### Phase E — Standardise separately and report sensitivity

Module: `pipeline/score_standardization.py` (Step 13).

Run Step 13 from a completed Step 12 checkpoint with:

```bash
python run_pipeline.py --start-from 13 --stop-after 13 \
  --scores-input path/to/raw_scores --standardization-output path/to/phase_e
```

Step 13 verifies the Step 11 checkpoint recorded by Step 12. If you moved the
checkpoint, pass its new directory with `--eligibility-input`. The reference
genotype files must be accessible for the locus contribution report. For later
samples with harmonised dosages, `apply_frozen_calibration` accepts a saved
model from `standardization.json` and applies its parameters and imputation.

1. Fit the two mean/SD pairs from exactly `R`, using the definitions above.
   Do not restandardise by biological domain, subpopulation or each future
   scoring batch. If subgroup summaries are useful, retain the common reference.
2. Persist both parameter pairs, `ddof`, reference count and hash, eligible-set
   hash, counted-allele/weight hash, genotype/source/configuration hashes,
   imputation policy, phenotype definition and model version.
3. Write both raw and standardised scores on the same individual row. For later
   individuals, reuse the frozen model and reference parameters rather than
   estimating new means, SDs or imputation frequencies from the new cohort.
   Missing required loci must trigger an explicit coverage policy, not silent
   scoring and recalibration of a different model.
4. Report Pearson and tie-aware Spearman correlation, distribution summaries,
   `z_weighted - z_equal`, rank changes and the largest magnitude-driven
   contributions using the centred definition below. Mark undefined correlations
   explicitly for constant scores.
   Predefine any rank-group comparisons; small samples and ties need clear rules.
5. Report sample/variant coverage, all exclusions, direction transformations,
   residual LD, relatedness/population composition and source limitations. Include
   the number of fully imputed scores; any observed-only summary uses the same
   predeclared subset for both scores and retains the original calibration.

To attribute the standardised difference to loci without comparing incompatible
raw units, define `gbar_j = mean(d_ij over exactly R)` after the common imputation:

```text
delta_z_contribution_ij = (w_j / sigma_weighted - u_j / sigma_equal) * (d_ij - gbar_j)
sum(j in V_t) delta_z_contribution_ij = z_weighted_i - z_equal_i
```

Persist `gbar_j` when publishing contribution reports. This decomposition is
invariant to a consistent counted-allele swap, unlike uncentred raw contributions.

Gate: within `R`, each z-score has mean approximately 0 and population SD
approximately 1, with a declared numeric tolerance. Both use the same reference
IDs and finite output rows. Correlation measures sensitivity to magnitudes;
it does not establish predictive accuracy, causal biology or absolute risk.
Predictive validation is optional. If suitable independent data are available,
predefine the measured outcome and evaluate both
frozen scores on the same independent people with that outcome recorded.
Check for overlap with discovery samples. Choose
any combination weights or tuning parameters on separate training data. If
independent outcomes are unavailable, report coverage and score agreement and
mark predictive accuracy as unevaluated.

### Figures for the thesis

1. **How much does weighting change individual scores?** For each completed
   trait/domain pair, plot the equal-weight z-score on the horizontal axis and
   the weighted z-score on the vertical axis. Each point represents one person.
   Use identical axis limits and equal axis scaling. Draw the equality line
   (`y = x`): above it, weighting raises the person's relative score; below it,
   weighting lowers it. Use transparency or point counts for overlapping points.
   Label the number of people and retained SNPs. Mark fully imputed scores
   separately and give their count. This figure measures agreement between
   methods. [Illustrative scatterplot using simulated data](paired_scores_example.png)
2. **How many SNPs support each score?** For each trait, show horizontal bars
   by primary domain for the number of pre-clumping candidates, verified
   effects, variants passing genotype/allele checks and variants retained
   after LD clumping. Label counts directly and show domains with zero
   retained SNPs. Build this figure from the eligibility audit so it also
   covers models that could not produce scores.

Generate these figures from the same run as the reported tables. Verify plotted
sample counts against the individual score table and stage counts against the
eligibility audit. For a one-SNP score, note that separate standardisation makes
the two scores identical when the reference variance is positive. Use measured
outcomes in independent data for any claim about predictive accuracy.

## 4. Proposed production outputs and runner integration

These are later implementation details. The initial settings table can use any readable format.

Use a new model/version directory under `results/scores/`; keep the existing
candidate-panel artifacts intact and trace them by hash.

| Artifact                                                  | Required content                                                                                                                                                                              |
| --------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `upstream_manifest.json`                                | Pre-clumping Step 7 snapshot, biological scoring rules/version, domain assignments and ranks, discovery analysis and reference fingerprints, actual trait-specific LD settings and sample IDs |
| `effect_associations.tsv`                               | Raw and curated source associations, stable IDs, alternatives and verification evidence                                                                                                       |
| `eligibility_audit.tsv`                                 | Trait, primary domain, candidate, biological priority score and domain rank, discovery tie-break p-value, harmonisation/QC status, LD decision, retained index and exclusion reason           |
| `eligible_variants.tsv`                                 | Exactly `V_t`, both coefficients, counted alleles, reference dosage means if reporting contributions, and source association IDs                                                            |
| `sample_qc_pool.tsv`                                    | Common pre-scoring locus pool and the policy used to freeze development `I`/`R`                                                                                                           |
| `selected_samples.tsv`, `reference_samples.tsv`       | Exact `I` and `R`, population/pedigree/QC information                                                                                                                                     |
| `reference_frequencies.afreq`                           | Frozen allele frequencies from `R`, matched to eligible loci                                                                                                                                |
| `individual_scores.tsv`                                 | Trait, primary domain, model ID, sample identity, two raw scores, two z-scores, common eligible count, dosage-aware observed/imputed counts and coverage status                               |
| `standardization.json`                                  | Separate means/SDs and all model/reference/weight hashes                                                                                                                                      |
| `figures/`                                              | Paired-score scatterplots for completed models and SNP selection counts for all requested trait/domain pairs                                                                                  |
| `sensitivity.tsv`, `qc_report.txt`, `manifest.json` | Comparison metrics, reconciliation, commands, versions, provenance and completion status                                                                                                      |

The runner exposes Steps 10–13 and defaults to stopping at Step 9.
Use `--score-config` for effect curation and when running from Step 10 into scoring.
Starting at Step 10 requires the ranked pre-clumping Step 7 table and effect sources.
Steps 8–9 are a separate biological output and their retained list is never
substituted for the prediction input.
Reject reversed/empty step ranges and scoring starts without a matching score
configuration; do not return success after doing no work. Update the existing
test asserting `max(STEPS) == 9`: registered stages may extend to 13 while the
default stop is independently tested to remain 9. Test opt-in scoring, CLI and
Python API dispatch, intermediate restarts, and missing configuration errors.
After preparing the study settings JSON, run Steps 10–13 with four new output directories:

```bash
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config "${SCORE_CONFIG:?Set SCORE_CONFIG to your study settings JSON}" \
  --effects-output results/scores/run1/10_effects \
  --eligibility-output results/scores/run1/11_eligibility \
  --scores-output results/scores/run1/12_raw_scores \
  --standardization-output results/scores/run1/13_standardized
```

Add standalone CLIs for the new stages. Validate upstream hashes/configuration
when restarting at an intermediate stage, so an old effect table, sample list
or standardisation file cannot be combined with a different model. Persist
validated stage checkpoints under an immutable run ID for resumability, and
keep failed/ineligible-model audits there. Only publish a completed paired-model
directory and completion marker atomically after both scores and all calibration
checks succeed. Do not leave a new weighted file beside an old equal-weight
file that appears to form a valid pair.

Hash the exact bytes parsed by every small-input stage. For large genotype and
Catalog sources, establish/verify content hashes and pin immutable snapshots;
resolve and fingerprint each symlink target, not just a prefix path. Reusing an
unverified checksum file or hashing a mutable source only after calculation does
not establish which bytes were read. A legacy frozen panel without its original
manifest may be used only with its known provenance limits declared; historical
LD sample membership/parameters cannot be certified from counts alone. To certify
fresh upstream lineage, rerun repaired Steps 8–9 under recorded settings into new
versioned outputs.

Separate the frozen model identity (effects, alleles, eligible loci, reference
population/frequencies/calibration) from later scoring-batch identities. A new
batch records its own genotype/sample hashes and the unchanged model hash; it
does not require reference individuals to be present in that batch or trigger
new reference fitting. Development requires `R` subset of `I` as specified above.

## 5. Required validation

| Check                           | Acceptance criterion                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| ------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Existing baseline               | Full existing suite and lint pass in supported Python; Steps 6–9 and CLI integration are restored.                                                                                                                                                                                                                                                                                                                                                                                                                          |
| Upstream selection              | Decimal p-values retain extreme ordering; exact p-value ties, domain-order changes and raw row permutations select the same scientific association/domain and canonical tags.                                                                                                                                                                                                                                                                                                                                                |
| Lineage and LD settings         | Test non-default Step 8 settings through Step 9; reject mismatched manifests; preserve tiny p-values and literal `NA` through Steps 1–9; checkpoint/input/reference hashes bind the actual snapshots.                                                                                                                                                                                                                                                                                                                     |
| Evidence completeness           | For upstream reruns, missing source files and request failures remain distinct from confirmed no evidence; cache policy reaches Step 5; nonsignificant tissue matches cannot silently satisfy a claimed significant-tissue bonus.                                                                                                                                                                                                                                                                                            |
| Effect recovery                 | Repeated rsIDs across traits/studies stay distinct; exact source identity is retained; missing metadata blocks eligibility rather than guessing.                                                                                                                                                                                                                                                                                                                                                                             |
| Direction/scale                 | Fixtures cover positive/negative beta, unsigned decrease text, OR above/below 1, already-log OR, OR <= 0, zero effects, infinities and incompatible units/models.                                                                                                                                                                                                                                                                                                                                                            |
| Harmonisation                   | Test EA=REF, EA=ALT, complements, counted-allele swaps, unresolved palindromes, build mismatch, duplicate rsIDs, indels, multiallelic and multi-SNP exclusions.                                                                                                                                                                                                                                                                                                                                                              |
| Prediction selection            | Two correlated candidates in one domain: the higher biological rank lacks a verified effect for trait A. The eligible neighbour survives for A even if Step 9 dropped it. For trait B, where both qualify, the higher biological rank wins even with a larger discovery p-value. Swapping their ranks swaps the retained SNP in both scores. With equal ranks, test discovery p-values, missing values, canonical-key ties and row-order invariance. An eligible SNP outside LD with the others survives regardless of rank. |
| Domain reporting                | A retained correlated pair spanning two domains appears in the cross-domain audit. Shared variants across trait models are counted before combination. Empty domains have an explicit count and status.                                                                                                                                                                                                                                                                                                                      |
| Paired membership               | Weighted/equal used-variant IDs and sample IDs exactly equal their shared manifests; engine omissions fail before publication.                                                                                                                                                                                                                                                                                                                                                                                               |
| Reference membership            | Development rejects duplicate/unknown reference IDs and `R` outside `I`; post-QC counts/IDs reconcile, and original LD samples remain separately recorded.                                                                                                                                                                                                                                                                                                                                                               |
| Missing calls                   | Both scores use fixed-reference imputation; `I != R`, nonfounder and dosage-present/hardcall-missing fixtures detect wrong default frequencies or missingness. Observed/imputed counts reconcile and fully imputed pairs are flagged.                                                                                                                                                                                                                                                                                      |
| Raw arithmetic                  | Independent tiny genotype fixtures reproduce sums for mixed signs and dosage values. Test the real installed PLINK in addition to command mocks.                                                                                                                                                                                                                                                                                                                                                                             |
| Separate standardisation        | Use a mixed-magnitude fixture where weighted/equal means and SDs differ. Verify each independently against known values with `ddof=0`.                                                                                                                                                                                                                                                                                                                                                                                     |
| Reference reuse                 | Scoring a later batch preserves saved means/SDs/frequencies and produces the same value for an individual scored alone or in a larger batch.                                                                                                                                                                                                                                                                                                                                                                                 |
| Invariants                      | Positive global rescaling, including very small weights, leaves weighted z-scores unchanged within scale-aware tolerance. Equal nonzero magnitudes give identical paired z-scores. Allele swaps with corresponding frequency/mean transformations preserve z-scores and the expected raw-score constant shift.                                                                                                                                                                                                               |
| Contributions                   | Centred locus contributions reconcile to `z_weighted - z_equal` and are unchanged by a consistent counted-allele swap.                                                                                                                                                                                                                                                                                                                                                                                                     |
| Degenerate inputs               | Empty eligible set, no-call loci, too few reference samples, zero SD and polymorphic loci with cancelling effects produce clear audited failures; a singleton variant is labelled as a limited comparison.                                                                                                                                                                                                                                                                                                                   |
| Reproducibility and publication | Row permutations preserve selected scientific associations and numerical results, while source IDs/hashes may change. Fixed inputs give deterministic scientific outputs. Failed/interrupted runs expose audits/checkpoints but no completed model; resume verifies dependencies.                                                                                                                                                                                                                                            |
| Full local acceptance           | After phenotype/allele verification, run one real phenotype pair; reconcile every exclusion and sample, inspect dosage alignment, verify both reference z-distributions and review sensitivity results.                                                                                                                                                                                                                                                                                                                      |

For each trait within a domain, verify that biological priority determined the
clumping order after eligibility was established. The resulting score pair must
also satisfy all four properties:

1. Every weighted coefficient is a validated phenotype-specific signed beta or
   log odds ratio, oriented to the counted allele.
2. Every equal-weight coefficient is the sign of that same coefficient.
3. Both score calculations use exactly the same eligible variants, dosages,
   imputation policy and selected 1000 Genomes individuals.
4. Each complete score has its own fitted mean/SD, estimated in exactly the
   same explicitly defined reference individuals and saved for reproducible reuse.
