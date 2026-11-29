# Step 8: biology-aware LD clumping within domains

Step 8 reads `results/07_domain_normalized_ranked_snps.tsv` and writes
`results/08_domain_ld_clumped_snps.tsv`. It preserves every original row and
column and annotates LD redundancy. Correlated variants can repeat the same
genetic signal; identifying this redundancy supports a smaller candidate panel
while preserving the biological priorities established in Steps 6–7.

## Selection method

Selection is independent within each `PRIMARY_DOMAIN`. `DOMAIN_TAGS` does not
replicate a SNP into multiple selection groups. A SNP in one domain cannot
clump a SNP in another domain, even if their r² is 1. Cross-domain overlap is
left for downstream scientific review; Step 9 preserves this within-domain selection policy.

Required input columns are `SNP`, `PRIMARY_DOMAIN` and `DOMAIN_RANK`. Step 8
matches `SNP` identifiers to the PVAR ID column. Duplicate SNP IDs in Step 7
and malformed inputs are errors. A candidate ID occurring in multiple reference
records remains `ambiguous_reference`: all its records are excluded from PLINK
extraction and greedy selection, without choosing an allele or deduplicating
genotypes. This applies even to records with identical coordinates and alleles.
Unmatched SNPs remain `missing_reference`. Both kinds of unresolved SNPs are
preserved with blank LD values and cannot clump other candidates.

Within each domain, reference-matched SNPs are ordered using:

1. `DOMAIN_RANK` ascending (rank 1 has highest priority).
2. `DOMAIN_PERCENTILE` descending, when present.
3. `SNP_PRIORITY_SCORE` descending, when present.
4. `GWAS_P_VALUE` ascending, when present.
5. `SNP` lexicographically ascending.

Missing optional tie-break values sort last. The same ordering is used for
the output, preceded by `PRIMARY_DOMAIN` ascending, and includes unmatched
rows. Input row order and PLINK output order do not determine the result.
Step 7's `SNP_PRIORITY_SCORE`, `DOMAIN_RANK`, `DOMAIN_PERCENTILE` and `DOMAIN_SIZE`
are preserved. `GWAS_P_VALUE` is only a late tie-breaker, never the main
selection criterion.

The highest-priority available SNP is retained. Lower-priority SNPs in the same
domain are marked `clumped` when they are on the same reference chromosome,
within the configured physical window and have r² at least the configured
threshold with that retained SNP. Selection continues from the next SNP not
already clumped. A clumped SNP does not clump further SNPs: for a chain A–B–C
where only A–B and B–C meet the threshold, retaining A removes B but permits C.
If several retained SNPs could clump a variant, the first in priority order
supplies its `LD_INDEX_SNP`.

This is a biology-aware greedy procedure implemented in Python. Biological
scores and percentiles describe evidence priorities, not association-test
p-values; they are never passed as fabricated p-values to PLINK `--clump`.

## LD calculation and dependency

PLINK 2 must be installed and callable (`plink2 --version`). The implementation
checks locally supported LD flags and uses `--r2-unphased` for squared
correlation between unphased genotype/dosage vectors. It requests chromosome,
position, variant ID and major/nonmajor allele columns. The latter retain the
allele-collapse interpretation for multiallelic records without inventing an
effect allele. This is an LD redundancy calculation, not effect-size estimation
or allele harmonization for a PRS. See the [PLINK LD documentation](https://www.cog-genomics.org/plink/2.0/ld#r).

Matched candidates across domains may be extracted together for a single
batch LD calculation; this is only LD acquisition. Python applies the
selection rules separately per domain. PLINK is not launched once per SNP.
The variant-count window is expanded to cover the entire candidate list,
while `--ld-window-kb` applies the configured physical window. Pair reports use
`--ld-window-r2 0` so Python applies the redundancy threshold explicitly and
low/undefined correlations can be audited. The written-variant report checks
that candidate variants were actually processed. Founder allele counts from
`--freq counts --ac-founders` are retained for audit. Exact counts identify
monomorphic variants (one allele accounts for all observations) and variants
with no observed founder alleles. These remain `unevaluable_reference`, with
blank LD values, and cannot be selected or clump another SNP. This check uses
all alleles for multiallelic records and avoids rounded allele frequencies.
See [PLINK allele-count documentation](https://www.cog-genomics.org/plink/2.0/basic_stats#freq).
Required pairs are computed among the remaining candidates. Any other missing
or undefined LD for a relevant within-domain pair remains an error; no missing
pair is treated as evidence of independence.

The supplied panel retains pedigrees. Step 8 derives an explicit keep list
of pedigree founders from the PSAM for PLINK: 525 of the 633 EUR samples in
this prepared panel.
Founder status does not guarantee mutual unrelatedness. The local version
used for initial preparation was `PLINK v2.0.0-a.7.10 M1 (29 Sep 2026)`;
each Step 8 report records the version actually used for that run.

## Parameters and paths

`pipeline/config.py` defines methodological parameters and a portable
`pathlib` reference prefix derived from the project root:

| Setting | Default | Meaning |
|---|---|---|
| `LD_R2_THRESHOLD` | `0.20` | Clump when r² ≥ threshold |
| `LD_WINDOW_KB` | `500` | Same-chromosome separation ≤ 500,000 bp |
| `LD_REFERENCE_PREFIX` | `European GRCh38 reference panel/output/1000G_EUR_hg38` | Common prefix of `.pgen`, `.pvar`, `.psam` |

Both boundaries are inclusive. These choices are configurable methodological
assumptions, not universal biological constants. Ancestry, reference sample
composition, thresholds and window length can change the results. EUR LD
does not establish redundancy in other ancestries, and the window does not
evaluate long-range LD.

`GWAS_PIPELINE_LD_REFERENCE_PREFIX` overrides the reference prefix and `PLINK2`
overrides the executable. Standalone CLI options support explicit run settings:

```bash
python run_pipeline.py --start-from 8 --stop-after 8
python -m pipeline.ld_clumping \
  --input results/07_domain_normalized_ranked_snps.tsv \
  --output results/08_domain_ld_clumped_snps.tsv \
  --report results/08_domain_ld_clumped_snps_report.txt \
  --reference-prefix "European GRCh38 reference panel/output/1000G_EUR_hg38" \
  --plink plink2 \
  --r2-threshold 0.20 \
  --window-kb 500 \
  --intermediate-dir results/intermediate/step08_ld
```

The module also exposes `run_ld_clumping` for pipeline integration.

## Output columns and QC

All Step 7 columns and values are preserved; Step 8 adds:

| Column | Interpretation |
|---|---|
| `LD_REFERENCE_MATCH` | Boolean indicating an unambiguous rsID match in the reference |
| `LD_STATUS` | `retained`, `clumped`, `missing_reference`, `ambiguous_reference` or `unevaluable_reference` |
| `LD_INDEX_SNP` | Self for retained SNPs; higher-priority retained SNP in the same domain for clumped SNPs; blank for unresolved SNPs |
| `LD_R2` | Pairwise r² with the retained index for clumped SNPs; blank otherwise |
| `LD_DISTANCE_BP` | Absolute reference-position separation from the retained index for clumped SNPs; blank otherwise |

`retained` means a represented SNP survived these particular LD rules; it
does not establish causal importance or global independence. `clumped` SNPs
remain available for audit. `missing_reference` means LD could not be
evaluated; it is neither retention nor exclusion from a final panel.
`ambiguous_reference` means the rsID occurs in multiple reference records and
LD could not be assigned to a unique record. `LD_REFERENCE_MATCH` is false for
both unresolved statuses; neither is assumed independent.
`unevaluable_reference` means a unique reference match has monomorphic/no-call
founder genotypes, so LD cannot be evaluated. Its `LD_REFERENCE_MATCH` is true,
but it is neither retained nor clumped. The manifest records the reason.

On successful completion, `results/08_domain_ld_clumped_snps_report.txt` records
PLINK version, reference prefix/build, build-compatibility limitations, sample information, parameters,
total rows, unique-match/missing/ambiguous counts and unique-match percentage,
and unevaluable/retained/clumped counts. Ambiguous and unevaluable candidate IDs
are listed explicitly. Per-domain input, matched, missing, ambiguous,
unevaluable, retained and clumped counts
support reconciliation: input = matched + missing + ambiguous, and matched =
retained + clumped + unevaluable. The logger reports the same core counts. Missing executable,
reference files or input; malformed records; duplicate Step 7 SNP IDs; and
invalid required columns produce explicit errors.

Step 8 saves `08_domain_ld_clumped_snps.manifest.json` beside the clumped table.
It records the checksums of the parsed Step 7 input and published Step 8 table,
the actual LD settings, founder IDs, and SHA256 fingerprints of the resolved
PGEN, PVAR and PSAM files. Keep the manifest and table together for Step 9.

Provenance files are kept together in `results/intermediate/step08_ld/`.
They include the founder and candidate lists, `.vcor` pair report, `.acount`,
`.snplist`, PLINK `.log`, captured output and a copy of the manifest.
The manifest includes
the duplicate-reference policy and every candidate record with an ambiguous ID
(chromosome, position, REF and ALT). These record which variants,
LD pairs and command generated the decisions. Unevaluable reference candidates
and their reasons are also recorded. The pair report is needed only
when within-window pairs exist in a domain; if no candidates match, there is
no genotype call. Successful temporary workspaces are removed after publication.
Failures after workspace creation retain the `run_*` directory with `failure.txt`
and available diagnostics for inspection; earlier input/reference-validation
errors do not create a PLINK workspace. This directory is ignored by Git;
archive it with the TSV, QC report, reference checksums and software versions
for thesis reproducibility. Rerunning identical inputs, reference and settings
produces identical TSV ordering and LD decisions; runtime logs can contain
timestamps and environment-specific paths.

## Current real-data validation

The existing reference-matching audit identifies 12 candidate rsIDs that occur in multiple
reference records with different alleles. The
[reference-matching audit](../results/08_reference_matching_audit.tsv) records
all 269 Step 7 SNPs, their primary domains, reference-record counts and
allele-specific records. There are 251 present SNPs (93.31%): 239 uniquely
matched and 12 ambiguous; the other 18 SNPs are absent. Presence therefore
does not imply an unambiguous match suitable for LD calculation.

Step 8 extracts the 239 uniquely matched candidates while preserving
the 12 duplicates as `ambiguous_reference` and the 18 absent SNPs as
`missing_reference`. Seven uniquely matched candidates are monomorphic among
founders and remain `unevaluable_reference`; the remaining 232 enter greedy
selection. The TSV and QC report record the resulting LD decisions;
the verified run retained 145 candidates, clumped 87 and audited 1,599
within-window same-domain pairs. All 269 original rows and evidence fields
remain in the output.

The matching audit alone does not establish retained or clumped counts.
Resolving ambiguous SNPs for downstream analysis requires appropriate
coordinate/allele evidence and a corresponding uniquely identified reference
record. No automatic choice among allele records is made.

## Reference provenance and genome-build limitation

The expected reference is EUR GRCh38/hg38 from the 1000 Genomes collection
distributed by PLINK. The prepared sample count (3,202 before EUR selection)
is consistent with the high-coverage expansion of the Phase 3 sample collection,
not the historical 2,504-sample release. The [reference README](../European%20GRCh38%20reference%20panel/output/README.md)
records the evidence, limitations and reproduction steps using
`European GRCh38 reference panel/prepare_1000G_EUR.sh`.

The prepared PVAR identifies a GRCh38 reference FASTA and has GRCh38 chromosome
lengths. The existing Step 7 table contains rsIDs without genome coordinates
or a declared build. GTEx v10 annotations elsewhere in the pipeline do not
establish the build of every GWAS input. Therefore, compatibility of this
Step 7 snapshot cannot be independently established from available metadata.
Matching uses rsIDs and all physical-window calculations use the reference
positions; there is no implicit liftover or fabricated build declaration.

[Step 9](final_candidate_panel.md) assembles retained SNPs into the high-confidence
candidate panel and keeps missing/ambiguous/unevaluable variants unresolved in the
full audit. It adds no new clumping or biological cutoff. Downstream scientific
review must still consider cross-domain redundancy, EUR suitability and reference
provenance/relatedness, and resolve coordinate/build and effect-allele/effect-size
metadata needed by the intended analysis.
