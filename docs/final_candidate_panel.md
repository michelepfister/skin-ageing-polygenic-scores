# Step 09: final candidate-panel assembly and QC

Step 09 consumes the existing Step 08 LD audit and assembles the final biologically
prioritized, LD-reduced candidate SNP panel. It does not recalculate evidence or
LD, change Steps 01–08, or add a biological selection threshold. All original
columns and values, including ranks before LD filtering, remain unchanged.

## Decision policy

| Step 08 `LD_STATUS` | Step 09 `FINAL_PANEL_STATUS` | Decision |
|---|---|---|
| `retained` | `included` | Include as an LD-retained domain representative |
| `clumped` | `excluded_ld_redundant` | Exclude as redundant with the higher-priority retained index SNP in the same domain |
| `missing_reference` | `unresolved_missing_reference` | No unique reference variant was found; LD could not be established |
| `ambiguous_reference` | `unresolved_ambiguous_reference` | Multiple reference records share the rsID; available metadata cannot select one |
| `unevaluable_reference` | `unresolved_unevaluable_reference` | Reference match exists, but founder/reference data could not support LD evaluation |

Only retained SNPs enter the high-confidence panel. Missing, ambiguous and
unevaluable variants remain unresolved, not biologically invalid; they remain
visible in the full audit. No reference record is guessed, and unevaluable
variants are not assumed independent. `FINAL_PANEL_REASON` explains each decision;
clumped reasons identify the retained index SNP. The original `LD_INDEX_SNP`,
`LD_R2` and `LD_DISTANCE_BP` remain available for traceability.

There are no per-domain quotas, score cutoffs, new GWAS p-value thresholds or
percentile thresholds. Domain representation follows the Step 08 retained set.

## Post-LD ranking and ordering

The existing Step 08 validation/ordering helper is reused on the biological fields:
`PRIMARY_DOMAIN` ascending, `DOMAIN_RANK` ascending, `DOMAIN_PERCENTILE` descending,
`SNP_PRIORITY_SCORE` descending, `GWAS_P_VALUE` ascending, then `SNP` ascending.
Absent optional fields are skipped and missing optional values sort last. Tiny
GWAS p-values use Decimal sort keys rather than rounding to binary64 zero.

Included SNPs receive sequential `FINAL_DOMAIN_RANK` values 1 through N in this
order, and `FINAL_DOMAIN_SIZE` is N, the included count in their primary domain.
Biological ties are resolved by the same remaining keys as Step 08; these new
positions are not competition ranks. Both new fields are blank for excluded and
unresolved rows. Original `RANK`, `SNP_PRIORITY_SCORE`, `DOMAIN_RANK`,
`DOMAIN_PERCENTILE` and `DOMAIN_SIZE` are never overwritten.

The panel sorts by `PRIMARY_DOMAIN`, `FINAL_DOMAIN_RANK`, then `SNP`, all ascending.
The audit uses the Step 08 biological ordering. Fixed input bytes, paths and
manifest produce identical output files on repeated runs. Input row order does
not change panel or audit classification.

## Outputs and validation

Paths are configured in `pipeline/config.py` and inherit `GWAS_PIPELINE_RESULTS_DIR`:

| Configuration | Default output | Content |
|---|---|---|
| `STEP9_OUTPUT` | `results/09_final_candidate_panel.tsv` | Included SNPs only, with every source field and four new Step 09 fields |
| `STEP9_AUDIT` | `results/09_final_candidate_panel_audit.tsv` | Every Step 08 SNP, classified with a reason and nullable final ranks |
| `STEP9_REPORT` | `results/09_final_candidate_panel_report.txt` | Counts, per-domain decisions, policy, ordering, input SHA256 and file paths |

Input must have unique column names, unique nonempty SNP identifiers, nonempty
primary domains, positive integer domain ranks and all five Step 08 LD columns.
The existing ordering helper also validates optional biological sort keys.
Unknown or missing statuses cause an error. `LD_REFERENCE_MATCH` must agree with
the status: true for retained, clumped and unevaluable; false for missing and ambiguous.

Retained SNPs must identify themselves as `LD_INDEX_SNP`. Clumped rows must name a
higher-priority retained SNP in the same primary domain, with finite r² between
the Step 08 run's threshold and 1 inclusive, and a nonnegative integer distance
within that run's window. Other rows must have empty r²/distance fields. Unresolved
rows must also have an empty index SNP. Inconsistent input is rejected, not repaired.
Step 09 verifies the Step 08 table against the SHA256 in its companion manifest
and uses that manifest's LD settings, reference fingerprints and sample list.
For archived tables that predate this manifest, rerun Step 08 to establish provenance.

The runner reads source fields as strings (including blank cells and literal `NA`
annotations), and parses numeric copies only for ordering and validation. It hashes
the same input byte snapshot it reads. Input and all output paths must be distinct,
and validation completes before any output is written.

Explicit invariants require one audit row per input SNP and:

```
included + excluded_ld_redundant + all unresolved statuses = total input SNPs
panel SNP identifiers = Step 08 retained SNP identifiers
```

The current committed Step 08 snapshot has 267 SNPs: 141 included, 89 LD-redundant,
18 missing-reference, 12 ambiguous-reference and 7 unevaluable-reference SNPs
(37 unresolved). Included domain sizes are extracellular matrix 3, genomic
stability 51, inflammation 16, mitochondrial function 10, oxidative stress 20 and
pigmentation 41. These are regression expectations for this snapshot, never
hard-coded selection rules.

Unresolved SNPs are excluded even when no included SNP from the same domain lies
within the LD window, so a locus can be absent from the panel only because its
candidates are missing from the reference. In this snapshot that applies to two
loci, which are therefore not represented:

| Locus | SNP | Domain | Lead trait | Status |
|---|---|---|---|---|
| BRCA1/NBR2 | rs757820539 | genomic_stability | Telomere length (principal component 1) | missing from the 1000G EUR reference |
| GSTT2B/GSTT1 | rs140196 | oxidative_stress | GSTT1 protein level | missing from the 1000G EUR reference |

Including them would bypass the LD and genotype-availability checks, so they
remain excluded by design and should be named as a limitation.

## Execution and scientific limits

The pipeline now runs through Step 09 by default. Run it independently without
PLINK, raw databases or network access when the Step 08 table and its matching
`.manifest.json` file are available.

```bash
python run_pipeline.py --start-from 9 --stop-after 9
python -m pipeline.final_candidate_panel --help
python -m pipeline.final_candidate_panel --input step08.tsv \
  --output panel.tsv --audit audit.tsv --report report.txt
```

This is a candidate panel for downstream PRS development, not a finished PRS.
`SNP_PRIORITY_SCORE` is a biological prioritization score and is not a PRS
effect-size weight. Step 09 invents no alleles, betas, odds ratios or genotype weights.

The panel inherits [Step 08 reference/build and ancestry limitations](ld_clumping.md).
Clumping was performed independently within primary domains; Step 09 does not
establish global cross-domain LD independence or apply another clumping rule.
Unresolved variants require additional unique reference/coordinate/allele or
evaluable genotype evidence before reconsideration. Downstream PRS work still
requires appropriate GWAS effect sizes and effect/other-allele harmonization,
review of cross-domain LD redundancy and reference suitability, and independent validation.
