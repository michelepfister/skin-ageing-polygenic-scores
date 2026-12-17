# 6. System Design and Implementation

> Key for the review bullets below: **Cover** = content to write; **Files** = where the facts live; **FLAG** = outdated, missing or inconsistent; **QUESTION** = a decision whose rationale I could not find in the repository. Delete this block and the bullets once the text is drafted.
>
> How this chapter divides the work with chapter 5: chapter 5 says *what* is computed and why (biology, thresholds, statistics); chapter 6 says *how* the software does it. Refer back to chapter 5 for parameter values rather than repeating them.

## 6.1. Requirements and Design Goals

The requirements were not fixed in full at the outset. The project extends an earlier SNP-prioritisation workflow (Pfister, 2026), which covered candidate selection, the five evidence layers and the priority score (Steps 1–6). The within-domain ranking, the candidate panel, the trait-specific scores, the benchmarks and the follow-up analyses were added during the thesis, and several safeguards were added or tightened when errors were found (Appendix X).

**Functional requirements.** The system must:

1. extract the GWAS Catalog associations that match the domain genes and keywords (Section 5.3);
2. annotate each candidate with five evidence layers and combine them into a priority score (Section 5.4);
3. rank candidates within each domain and, from this ranking, build both the domain candidate panel (Steps 8–9) and the trait-specific scores (Steps 10–13);
4. calculate each trait-specific score with GWAS and equal weights and, optionally, biological weights, which were used in all reported analyses;
5. score the published PGS in the same sample and measure agreement (Sections 5.7 and 5.8);
6. run the perceived-age comparison with and without overlapping leads (Section 5.7.1);
7. support follow-up analyses that read the stored results without changing them (Section 5.8).

**Quality goals.** Table 6.1 lists the qualities the design aims for and the mechanisms that support them.

*Table 6.1. Quality goals and the mechanisms that support them.*

| Goal                            | Meaning in this system                                                              | Mechanism                                                                                                                                                                |
| ------------------------------- | ----------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Reproducibility                 | Same inputs, software and settings give the same outputs, traceable to their inputs | SHA-256 checksums from Step 8 onwards and for the GWAS Catalog file (Section 6.3); fixed bootstrap seed; Steps 10–13 and benchmarks never overwrite an output directory |
| Traceability                    | Excluded candidates, variants and samples are recorded with a reason                | Audit tables next to the outputs; ledger of matched GWAS Catalog associations                                                                                            |
| Transparent settings            | Thresholds, weights and paths are named settings, not unexplained numbers           | Configuration module; trait settings files; environment variables; named constants and command-line options (Section 6.6)                                                |
| Fail rather than guess          | Inconsistent or ambiguous input stops the run or is excluded and recorded           | Errors for missing columns, duplicates, invalid values and changed checksums (Section 5.3)                                                                               |
| Modest hardware                 | The full analysis runs on one computer                                              | Chunked reading, block-wise hashing, chromosome-wise matching of the largest scores                                                                                      |
| Compatibility                   | Inputs are read as distributed; an established tool handles genotypes               | PLINK 2 for Step 8 LD, genotype export, frequencies and scoring; other calculations in Python (Section 6.5)                                                              |
| Considerate use of web services | Repeated runs limit the load on external services                                   | Local caches for PubMed and UniProt; PubMed rate limit; failed requests marked, not cached                                                                               |

The configuration module, chunked reading, caching and rate limit come from the earlier workflow; the checksums, audit tables and overwrite protection were added during the thesis, some together with corrections (Appendix X). The goals are not guarantees: uncached genes are queried again and the web services change, a failed request is scored as absent evidence (none occurred in the reported run), the raw inputs of Steps 2–5 have no checksums, and dependencies are specified as version ranges (Sections 5.9 and 6.8).

**Out of scope.** The system is a single-user command-line research tool. It has no graphical interface, uses no individual-level phenotypes and fits no model: all weights come from published GWAS results or fixed rules.

### Notes for 6.1 (delete before submission)

- **Revised 16 December 2026** against the code, the Git history and the revised chapter 5.
- **Please confirm:**

  - **The imported workflow is Pfister (2026).** The Git history begins on 28 Sep 2026 (commits `817de40` and `8c4e55c`) with Steps 1–6: Catalog filtering, the four evidence modules, the PubMed and UniProt clients, `final_score.py`, `config.py`, tests and CI. The new modules were added on these dates:

    | Steps  | Component                           | Added     | Commit      |
    | ------ | ----------------------------------- | --------- | ----------- |
    | 7      | Ranking                             | 30 Sep    | `a954ae8` |
    | 8      | LD clumping                         | 1 Oct     | `7739b1c` |
    | 9      | Panel                               | 5 Oct     | `cc734fd` |
    | 10     | Effect curation                     | 29 Nov    | `9031fba` |
    | 11–12 | Eligibility and scoring             | 2 Dec     | `bfc8294` |
    | 13     | Standardisation                     | 3 Dec     | `0de8698` |
    | –     | Benchmarks                          | 3 Dec     | `552817a` |
    | –     | Follow-up scripts and perceived age | 7–11 Dec | –          |

    The draft assumes that the import on 28 Sep is the workflow cited as Pfister (2026), as Table 6.4 also does.
  - **"Single computer without a cluster":** change it to "laptop" if that is accurate.
- **Verified against the code and records:**

  - **Already in the imported workflow** (checked in `8c4e55c`):
    - the PubMed delay of 0.34 s without a key and 0.11 s with one;
    - the PubMed and UniProt caches;
    - Catalog chunks of 200,000 rows;
    - `config.py` with environment-variable overrides.
  - **Added during the thesis:**
    - the Step 8 manifest (`7739b1c`);
    - the Step 1 association ledger with `SOURCE_SHA256` (`9031fba`);
    - the overwrite protection (`FileExistsError`) in Steps 10–13 and the benchmarks.
  - **Failed web requests:**
    - [pipeline/pubmed_client.py](../pipeline/pubmed_client.py) and [pipeline/uniprot_mapping.py](../pipeline/uniprot_mapping.py) do not cache them.
    - They return 0 or no accession and set the status `request_failed`, stored in `PUBMED_LOOKUP_STATUS` and `UNIPROT_LOOKUP_STATUS`.
    - The run continues.
    - In the reported results the statuses are only `found`, `confirmed_zero_hits` and `confirmed_no_mapping`, so no request failed.
  - **Biological weighting is optional:** it is switched on with `--biological-evidence STEP7 SKIN_EXPRESSION` in [run_pipeline.py](../run_pipeline.py). Biological rows exist for all ten benchmark comparisons and for perceived age.
  - **PLINK 2** is used for the Step 8 r², the dosage export in Steps 11 and 13, the allele frequencies, the missingness and `--score`. Python computes:
    - the Step 11 and perceived-age LD from exported dosages;
    - the perceived-age genome-wide score;
    - standardisation;
    - all statistics.
- **Removed or narrowed:**

  - "The same inputs give the same outputs" is now a design aim, with the limits listed after the table.
  - "Every threshold and weight in one place" is replaced by the actual levels of configuration.
  - "PLINK 2 for all genotype operations" is narrowed.
  - "No candidate, variant or sample disappears without a recorded reason" is narrowed to the main selection steps.
  - "Robustness to web services" is renamed "Considerate use of web services", because repeated runs still depend on the services for genes that are not cached.
  - The Catalog file size, the chunk size and the hashing block size were dropped as too technical for 6.1.
  - The interpretation that the multi-SNP correction was "one source of the traceability goal" is replaced by a factual statement.
- **Inconsistencies in other sections (not edited):**

  - **6.6:** "each threshold and weight is defined once and can be found in one place (Section 6.1)" now contradicts 6.1.
  - **6.2:** around line 89, all genotype operations are said to be delegated to PLINK 2.
  - **6.5:** LD is said to be computed by PLINK 2.

  Fix these when those sections are revised.
- **Broken links in this file:** the review bullets of other sections were written when chapter6.md was at the repository root, so links such as `pipeline/config.py` don't resolve from `Thesis doc/`. The 6.1 notes use `../`.

## 6.2. Design Overview and System Architecture

The workflow was implemented as a Python package of 23 modules, a command-line runner and four analysis scripts, with PLINK 2 (Chang et al., 2015) as the only external program. Table 6.2 groups the modules by task; Appendix Z lists the inputs and outputs of each module, and Figure 6.1 shows their dependencies.

*Table 6.2. Modules grouped by scientific task.*

| Scientific task          | Steps  | Modules                                                                                                                         | Role                                                                                     |
| ------------------------ | ------ | ------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------- |
| Candidate selection      | 1      | `filter_gwas_catalog`                                                                                                         | Extracts matching associations, one per SNP (Section 5.3)                                |
| Biological evidence      | 2–5   | `skin_expression`, `eQTL_pQTL`, `literature_evidence`, `pathway_evidence`, `pubmed_client`, `uniprot_mapping`       | Produce the five evidence layers; the two clients query PubMed and UniProt (Section 5.4) |
| Prioritisation           | 6–7   | `snp_priority_score`, `domain_ranking`                                                                                      | Priority score and within-domain ranking                                                 |
| Domain candidate panel   | 8–9   | `ld_clumping`, `final_candidate_panel`                                                                                      | Rank-ordered clumping; panel assembly and checks                                         |
| Trait-specific scores    | 10–13 | `gwas_effects`, `reference_samples`, `score_eligibility`, `paired_scores`, `score_standardization`, `score_figures` | Effect curation, sample and variant eligibility, score versions, standardisation         |
| Benchmarking             | –     | `pgs001897_benchmark`                                                                                                         | Scores a published PGS and measures agreement (Section 5.7)                              |
| Perceived-age comparison | –     | `perceived_age_source`, `perceived_age`, `perceived_age_comparison`                                                       | Source preparation, scores and comparison (Section 5.7.1)                                |
| Shared infrastructure    | all    | `config`, `utils`                                                                                                           | Domain definitions, thresholds, weights, paths; table reading, gene splitting, hashing   |

**Components.** The runner, `run_pipeline.py`, calls Steps 1–13, each of which can also be run from its own module. All modules share the configuration and helper modules, and later modules reuse earlier functions, such as the PLINK 2 call of the clumping module. Only Steps 4 and 5 contact external services. PLINK 2 is called by Steps 8 and 11–13, the benchmark module and the perceived-age comparison to extract samples and variants, export dosages, estimate frequencies, compute the Step 8 LD and sum weighted dosages. Study-specific decisions, such as rank-ordered clumping and the Step 11 LD from exported dosages, are implemented in Python (Section 6.4).

The follow-up components are separate from Steps 1–13. The benchmark module and the perceived-age comparison have their own entry points; the latter reuses the functions of Steps 10–13. The analysis scripts compute the confidence intervals and figures, the lead-SNP and top-k comparison, the regional decomposition and the sensitivity analysis. They read stored results and write to their own folders; the decomposition reruns the benchmark, and the sensitivity analysis reruns Step 12, in temporary folders.

![Figure 6.1. Software architecture](figures/Figure_6_1_Software_architecture.png)

*Figure 6.1. Software architecture. PLINK 2 calculates linkage disequilibrium (LD) in Step 8 and exports the dosages from which Python calculates LD in Step 11. Figure 5.1 shows the corresponding study workflow.*

**Structure of the workflow.** Steps 2–5 each read the Step 1 candidates, and Step 6 combines their five layers. The full Step 7 ranking feeds the panel (Steps 8–9) and the trait-specific scores (Steps 10–13). The runner runs Steps 1–9 by default; options select the first and last step, and later steps read earlier outputs from the results folder or from checkpoint directories. Steps 10–13 were run separately for each of the nine traits. For skin colour and tanning, Steps 12 and 13 were rerun in a separate folder to add the biologically weighted scores. The perceived-age comparison ran Steps 10–13 for the Step 7 ranking and the Step 9 panel.

**Architectural decisions.**

- *Plain Python runner:* the steps follow a fixed sequence with few dependencies, and the analysis ran on one computer, so a workflow manager such as Snakemake or Nextflow was not needed.
- *Files between steps:* every intermediate result can be inspected and compared between runs, and a single step can be rerun (Section 6.3). Each step is a module with its own entry point, so it can be tested on its own (Section 6.7).
- *Two phases:* Steps 1–9 need no trait information; Steps 10–13 run on request per trait, so a trait can be added without rerunning the prioritisation.
- *PLINK 2 for genotype operations:* an established tool rather than a reimplementation, with study-specific calculations in Python (Section 6.5).
- *Separate follow-up analyses:* they read finished results and write elsewhere, so they do not modify the pipeline outputs.

### Notes for 6.2 (delete before submission)

- **Revised 16 December 2026** against [run_pipeline.py](../run_pipeline.py), the module imports, the saved results and the revised 6.1 and chapter 5.
- **Verified:**
  - **Module count:** 23 modules in `pipeline/`, not counting `__init__.py`, and 4 scripts in `scripts/`. Table 6.2 lists all 23. The former "Prioritisation and panel" row is split into "Prioritisation" (6–7) and "Domain candidate panel" (8–9), so that the two branches after Step 7 are visible.
  - **Standalone entry points:** the modules of Steps 1–13, the benchmark module, `perceived_age` and all four scripts have one (`__main__`).
  - **PLINK 2 callers:** `ld_clumping`, `score_eligibility`, `paired_scores`, `score_standardization`, `pgs001897_benchmark` and `perceived_age_comparison`. Step 9 does not call PLINK 2.
  - **Runner:**
    - The default is `--stop-after 9`.
    - `--start-from` and `--stop-after` select a subset of steps.
    - Steps 11–13 take checkpoints through `--effects-input`, `--eligibility-input` and `--scores-input`.
    - `--pgs001897-output` and `--pgs001937-output` run those two benchmarks after Step 13.
    - The other seven benchmarks were run with the benchmark module directly.
  - **Biological runs:**
    - The Step 12 manifests of skin colour and tanning have no `biological` entry. Their biological scores come from separate runs in `results/scores/<trait>/biological/12_raw_scores` and `13_standardized`.
    - The other seven traits record the biological increment of 0.10 in their single Step 12 run.
    - [pipeline/perceived_age.py](../pipeline/perceived_age.py) runs Steps 10–13 for the `step7` and `step9` candidate sets, always with biological evidence.
  - **Scripts that rerun pipeline code:** [scripts/regional_overlap.py](../scripts/regional_overlap.py) calls `run_benchmark`, and [scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py) calls `run_paired_scores`. Both work in a `TemporaryDirectory`.
- **Removed or narrowed:**
  - "each step adds one evidence layer";
  - "these dependencies are always met";
  - "run once per trait";
  - "PLINK 2 performs every operation on genotype files";
  - the general claim about when a workflow manager pays off;
  - the paragraph on settings, now a cross-reference to 6.6;
  - the claim that 6.8 lists the commit used. 6.8 has no commit, and the placeholder for the thesis version is in 5.9.1.
- **Please confirm:**
  - **Workflow manager sentence:** the reason "the dependencies are few and fixed, and the full analysis ran on a single computer" comes from your earlier answer and the previous draft. The sentence "A workflow manager … was therefore not used" states the decision without a wider claim.
  - **Module name:** the table names `pgs001897_benchmark`, although it serves all nine published scores, and the text says "the benchmark module". Remove the name from the table if you'd rather not show it.
- **Architecture point for 6.4 or the Discussion (not in the draft):** [pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py) imports its statistics from `scripts.thesis_figures`. A pipeline module therefore depends on an analysis script, which reverses the usual direction of dependency. It works because the scripts are run from the repository root.
- **Still open:**
  - **Appendix Z** (module inventory with inputs and outputs) still has to be written.
- **Figure 6.1:** placed with the caption from `Thesis doc/figures/Figure_6_1_caption.txt`. On 17 December its labels were checked against the text and the code: the panel box is now called "Domain candidate panel", as in Table 6.2, and a dashed arrow shows the pipeline writing to `results/`.
- **Out of date in the code (not changed):**
  - The Step 13 label in `STEPS` still says "and generate thesis figures"; those come from `scripts/thesis_figures.py`.
  - The `--domains` help text says "all longevity domains".
  - The old "(2.1) … (2.5)" step labels and the "longevity" wording in the docstring have already been fixed.

## 6.3. Data Flow and Processing Pipeline

Most data pass between steps as tab-separated tables (Table 6.3). Steps 2–5 each read the Step 1 candidates, and the full Step 7 ranking feeds both the panel (Steps 8–9) and the trait-specific scores (Steps 10–13); Figure 5.1 shows the same flow from the side of the analysis.

*Table 6.3. Main inputs, outputs and added content of each step. Outputs of Steps 1–9 are in `results/`; those of Steps 10–13 in a run directory under `results/scores/`.*

| Step and module                                 | Main inputs                                                           | Main outputs                                                                           | Added content                                                                                       |
| ----------------------------------------------- | --------------------------------------------------------------------- | -------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------- |
| 1 `filter_gwas_catalog`                       | GWAS Catalog file                                                     | `01_filtered_gwas_snps.tsv` (one row per SNP); association ledger; multi-SNP records | `SNP`, `GENE(S)`, domain tags, `PRIMARY_DOMAIN`, trait, p-value, position, risk allele, study |
| 2 `skin_expression`                           | Step 1 genes; HPA table                                               | `02_skin_expression_scores.tsv` (per gene)                                           | nTPM, `SKIN_EXPRESSION_SCORE`                                                                     |
| 3 `eQTL_pQTL`                                 | Step 1 table; GTEx; deCODE                                            | `03_eqtl_pqtl_evidence.tsv` (per SNP)                                                | `EQTL_SCORE`, `PQTL_SCORE`, matches, minimum p-values, source status                            |
| 4 `literature_evidence`                       | Step 1 genes; PubMed                                                  | `04_literature_evidence.tsv` (per gene)                                              | Hit count, `LITERATURE_SCORE`, lookup status                                                      |
| 5 `pathway_evidence`                          | Step 1 genes; UniProt; Reactome                                       | `05_pathway_evidence.tsv` (per gene and domain)                                      | Accession, pathways, `PATHWAY_SCORE`, lookup status                                               |
| 6 `snp_priority_score`                        | Tables of Steps 2–5                                                  | `06_snp_priority_score.tsv`                                                          | Gene-level scores per SNP, `SNP_PRIORITY_SCORE`, global rank, `PRIORITY`                        |
| 7 `domain_ranking`                            | Step 6 table                                                          | `07_domain_normalized_ranked_snps.tsv`                                               | `DOMAIN_RANK`, `DOMAIN_PERCENTILE`, `DOMAIN_SIZE`                                             |
| 8 `ld_clumping`                               | Step 7 table; reference panel                                         | `08_domain_ld_clumped_snps.tsv`; manifest; report; matching audit                    | Reference match, `LD_STATUS`, index SNP, r², distance                                            |
| 9 `final_candidate_panel`                     | Step 8 table and manifest                                             | `09_final_candidate_panel.tsv`; audit of all candidates; report                      | Panel status and reason, final rank                                                                 |
| 10 `gwas_effects`                             | Step 7 table; Step 1 table and ledger; trait settings; effect extract | `10_effects/`: verified effects, audits, manifest                                    | Alleles, signed effect, position, discovery p-value, verification evidence                          |
| 11 `score_eligibility`, `reference_samples` | Step 10 checkpoint; Step 7 table; reference panel                     | `11_eligibility/`: eligible variants, samples, frequencies, audits, manifest         | Counted allele, GWAS and equal weights, reference frequency                                         |
| 12 `paired_scores`                            | Step 11 checkpoint; Steps 7 and 2 tables if biologically weighted     | `12_raw_scores/`: raw scores, summary, manifest                                      | Raw scores per model, observed and imputed loci                                                     |
| 13 `score_standardization`, `score_figures` | Steps 11 and 12 checkpoints                                           | `13_standardized/`: z-scores, summaries, locus contributions, figures, manifest      | z-scores and rank comparisons between weightings                                                    |

**Input formats.** The GWAS Catalog, HPA, Reactome and (compressed, one protein per file) deCODE files are tab-separated text; the GTEx pairs are Parquet, read through `pyarrow`. PubMed and UniProt are queried through their web interfaces. The reference genotypes are a PLINK 2 fileset, the published scores PGS Catalog harmonised files, and the build conversion uses a UCSC chain file. For each trait, a JSON settings file and a tab-separated effect extract were prepared by hand (Section 5.2).

The GWAS Catalog file and the variant-level tables of Steps 1–9 are read with every column as text, and each step converts only the values it uses. This preserves identifiers, alleles and p-values in scientific notation exactly. Derived values are added as new columns and never replace source values.

**Interfaces between steps.** Variant-level tables (Steps 1, 3, 6–9) are keyed by rsID, gene-level tables (Steps 2 and 4) by gene symbol, and the Step 5 table by gene and domain. Step 6 attaches gene-level scores through the `GENE(S)` field (Section 5.4). Steps 3 and 6–8 keep every candidate and add columns, so the Step 8 table holds each candidate's full record. Step 9 writes the panel and an audit of all candidates. Steps 10 and 11 select variants and record the reasons for the others; from Step 12, tables hold one row per individual and model.

**Checkpoints.** Steps 10–13 hand over directories, called checkpoints, which the runner passes on or which can be named on the command line. These steps and the benchmark module build their output in a temporary directory and rename it only when all files and the manifest are written, and they refuse to write into an existing directory. A checkpoint is therefore never overwritten, and a failed step normally leaves nothing behind. The exception is Step 12, which publishes a diagnostic directory with status `scoring_failed` that Step 13 rejects. Steps 1–9 replace the files of an earlier run; Step 8 replaces its table and manifest only when both are complete.

**Manifests and checksums.** A manifest is a JSON file with the parameters, PLINK 2 version and commands, and SHA-256 checksums of selected inputs and outputs. Some checksums are only *recorded*; others are *verified* before use, and a mismatch stops the step:

- *Step 1* records the GWAS Catalog checksum in its ledger.
- *Step 8* records the checksums of its input, output and reference genotypes.
- *Step 9* verifies its Step 8 input against the Step 8 manifest.
- *Step 10* verifies the effect extract against the trait settings and records its inputs, but not its outputs.
- *Step 11* verifies that Step 10 used the same Step 7 table and records its inputs and outputs.
- *Step 12* verifies the Step 11 files and, with biological weighting, the Step 7 table; the Step 2 table is only recorded.
- *Step 13* verifies that Step 12 used the same Step 11 checkpoint.

Steps 11–13 and the benchmark module also check that the reference genotypes did not change during the run, and the benchmark verifies that it uses the same reference as Step 11. The follow-up analyses record their parameters, seeds, input and output checksums and, for the scripts, package versions. The raw inputs of Steps 2–5 have no checksums, and checksums do not show that another software environment would give the same results (Section 6.8).

**Local cache.** PubMed hit counts (keyed by gene and query vocabulary) and UniProt accessions (or their confirmed absence) are cached as JSON files. Repeated runs use the cache, but uncached genes are queried and failed requests are not stored, so results can still change with the online databases. `--no-cache` bypasses the cache (Section 6.6).

**Outputs.** Steps 1–9 write numbered files to `results/`. Each trait has a run directory under `results/scores/` with one subfolder per step and benchmark, plus `biological/` for the second skin colour and tanning runs. The perceived-age comparison and each follow-up analysis have their own folders. The reported results are under version control (Section 5.9.1); the Step 8 working files and most compressed benchmark audits are excluded, and the raw inputs are obtained from their sources.

### Notes for 6.3 (delete before submission)

- **Revised 16 December 2026** against the code, the `results/` folder, the manifests, chapter 5 and the revised 6.1 and 6.2.
- **Verified:**
  - **Inputs and outputs:**
    - The column headers of all `01_`–`09_` tables and of the `crp` run directory were checked.
    - Step 2 has rows only for the 84 genes with a skin record.
    - Step 5 has 832 rows, one per gene and domain.
    - Step 6 also adds a global `RANK`.
    - Steps 3 and 6–8 keep all 267 candidates.
  - **Step 10 inputs:** `run_gwas_effects(STEP7_OUTPUT, STEP1_ASSOCIATIONS, GWAS_CATALOG_FILE, STEP1_OUTPUT, …)` in [run_pipeline.py](../run_pipeline.py). The Step 1 candidate table is an input, so it is now in the table.
  - **Step 12, biological inputs:** `--biological-evidence STEP7 SKIN_EXPRESSION`. `_biological_evidence` checks the Step 7 table against Step 11's `step7_sha256` and only records the checksum of the Step 2 table.
  - **Step 13 comparisons:** `delta_z`, `weighted_rank`, `equal_rank` and `rank_change` compare GWAS-weighted with equal-weighted scores only (`_sensitivity` in [pipeline/score_standardization.py](../pipeline/score_standardization.py)). For biological scores only `biological_z` and `biological_vs_weighted_spearman` are computed.
  - **Reading tables:**
    - `read_snp_table` and the GWAS Catalog reader use `dtype=str`.
    - The HPA table is read with `nTPM` as float, and the GTEx pairs with `Pval` as float.
    - In Step 6 the runner reads the Step 2, 4 and 5 tables with `pd.read_csv` and its default type inference.
  - **Checkpoints:**
    - Steps 10–13 and the benchmark module stage their output in a `TemporaryDirectory`, rename it into place and raise `FileExistsError` if the target exists.
    - On failure, Step 12 publishes a `diagnostics` directory (PLINK 2 logs and a manifest with `scoring_failed`) under the output name.
    - Step 13 accepts only `raw_scores_complete` or `no_eligible_models`.
    - Step 8 stages its table and manifest and keeps the diagnostics of a failed run in `results/intermediate/step08_ld/`.
  - **Checksums:**
    - `effect_manifest.json` (Step 10) has no `outputs_sha256`.
    - Step 11's manifest is named `upstream_manifest.json` and records `input_hashes` and `outputs_sha256`.
    - Step 9 checks `output_sha256` of the Step 8 manifest.
    - The reference checks are "Reference files changed during Step 11/12/13" and the benchmark's "reference fingerprint differs from the Step 11 manifest".
  - **Cache:**
    - The PubMed cache key is the gene plus a hash of the query vocabulary.
    - UniProt also caches confirmed absences.
    - Failed requests and legacy zero or null entries are queried again.
    - `--no-cache` sets `use_cache=False`, so the cache is neither read nor written.
  - **Version control:** `git ls-files` lists three uncompressed audits: `ease_of_tanning/benchmarks/PGS001937/variant_audit.tsv`, `skin_colour_pgs001897/pgs001897/variant_audit.tsv` and `perceived_age/benchmark_variant_audit.tsv`. The `*.tsv.gz` audits are excluded by `.gitignore`.
- **Removed or changed:**
  - The UCSC chain file is no longer described as part of the cache. It is now listed as an input format, with the conversions described in 5.3.
  - The claim that a repeated run "gives the same evidence scores" is removed.
  - Table 6.3 has four columns instead of five ("Step and module" merged). File names and column lists were shortened.
- **Suggestion, not done:** a complete inventory of the files and columns of each step would suit an appendix. Appendix Z, the module inventory planned in 6.2, could hold it, and Table 6.3 would stay as the overview.
- **Please confirm:** the skin colour benchmark folder is called `pgs001897/`, while the other traits use `benchmarks/<PGS ID>/`. The draft says "one for each benchmark" without naming the folders.
- **Inconsistencies in other sections (not edited):**
  - **6.4**, around line 373: "computes the differences and rank changes between methods". They are computed only between GWAS-weighted and equal-weighted scores.
  - **6.5**, around line 422: "Reading every column as text … keeps identifiers, alleles and p-values exactly as in the source" is too broad; see "Reading tables" above.
  - **6.7**, around line 520: "every file read from an earlier step must match the checksum in that step's manifest" is too broad. Step 10 records no output checksums, and the Step 2 table is not verified by Step 12.
  - **6.6:** the table of environment variables and the `--no-cache` wording are consistent with 6.3. The "one place" sentence flagged in the 6.1 notes is still open.
- **Resolved:**
  - Figure 5.1 has been created; the note saying it was not drawn is removed.
  - The note about Steps 11–13 checking the reference genotypes is now part of the text.
  - The note about `biological_raw` and `biological_z` being filled only on request is in the table.
- **Not mentioned:** `results/corrected_qtl_evidence/`, which documents the rerun after the eQTL/pQTL correction of 6 Dec. It belongs in Appendix X.

## 6.4. Detailed Algorithm and Component Design

This section describes the internal logic of the main components; parameter values are justified in Chapter 5. Candidate selection, biology-first LD clumping and paired scoring are given as pseudocode (Algorithms 6.1–6.3).

**Origin of the components.** Table 6.4 shows which components were adapted from the earlier workflow (Pfister, 2026) and which were developed for this thesis. The corrections to Steps 1, 3 and 5 are listed in Appendix X.

*Table 6.4. Components adapted from the earlier workflow and components developed for this thesis.*

| Component                                                                                                              | Steps  | Origin  | Changes made for this thesis                                                                                                                                            |
| ---------------------------------------------------------------------------------------------------------------------- | ------ | ------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Domain definitions, gene-and-trait matching, chunked reading, deduplication by lowest p-value, primary domain and tags | 1      | Adapted | Whole-word keyword matching; multi-SNP records excluded and kept separately; ledger of matched associations; stop if the Catalog changes while read                     |
| Evidence layers                                                                                                        | 2–5   | Adapted | Domain-specific Reactome pathways; all significant GTEx pairs instead of lead variants; pQTL support only at genome-wide significance; 33 instead of 11 deCODE proteins |
| Priority score, global rank, priority classes                                                                          | 6      | Adapted | Pathway score looked up for the SNP's primary domain                                                                                                                    |
| Within-domain ranking; biology-first clumping; panel assembly                                                          | 7–9   | New     | –                                                                                                                                                                      |
| Effect curation, eligibility, paired scoring, standardisation                                                          | 10–13 | New     | –                                                                                                                                                                      |
| Benchmarking, perceived-age comparison, analysis scripts                                                               | –     | New     | –                                                                                                                                                                      |

The table records where code originated, not what is methodologically new. The *methodological* contributions are the within-domain ranking, its use as the clumping order (Steps 8 and 11) and the paired comparison of three weightings on identical variants, samples and dosages (Steps 12–13); the underlying operations are standard. The ledgers, checkpoints, manifests, audits and benchmark registry are *software* contributions that add traceability without changing the method. Matching, harmonisation, call-rate filters, PLINK 2 scoring, standardisation and the confidence intervals follow *established* practice.

**Candidate selection (Step 1).** The criteria are given in Section 5.3.

*Algorithm 6.1. Domain-specific candidate selection (Step 1).*

```text
Input:  GWAS Catalog association file F
        for each domain d: gene list G_d and keyword list K_d
Output: candidate table (one row per SNP), association ledger, multi-SNP table

 1  h ← SHA-256 checksum of F
 2  for each record a of F, read in chunks of fixed size:
 3      D(a) ← all domains d for which
 4             a gene of G_d occurs as a whole word in the mapped or reported gene field of a, and
 5             a keyword of K_d occurs as a whole word or phrase in the trait of a
 6      if D(a) is empty: continue with the next record
 7      add a to the association ledger, with an identifier derived from h, its record number
            and its content
 8      if a reports a haplotype or an SNP–SNP interaction:
 9          add one row per listed rsID to the multi-SNP table; continue with the next record
10      for each rsID s listed in a: add (s, a, D(a)) to the candidate associations
11  stop with an error if F changed while it was read
12  for each SNP s among the candidate associations:
13      keep the association of s with the lowest p-value
            (invalid or missing p-values rank last; remaining ties are broken by fixed record fields)
14      primary domain of s ← the first domain of D(kept association) in the fixed domain order
15      domain tags of s ← the union of D(a) over all candidate associations of s
16  for each row of the multi-SNP table: record whether its rsID has a row in the candidate table
```

Chunked reading keeps memory use proportional to the number of matches rather than the file size. Records without an rsID enter the ledger but yield no candidate. In the reported run, each of the 409 matched associations matched a single domain, so the domain order in line 14 never mattered.

**Priority score and ranking (Steps 6 and 7).** Step 6 combines the five scores with the weights of Section 5.4, taking eQTL and pQTL per SNP and the gene-level scores from the best gene, with the pathway score looked up for the primary domain. It also assigns the descriptive global rank and priority classes, which no later step uses. Step 7 adds the within-domain rank, percentile and domain size. Neither step removes candidates. The within-domain rank sets the order of clumping in Steps 8 and 11 and of the panel in Step 9.

**Biology-first LD clumping (Step 8).** Standard clumping, such as PLINK's `--clump` (Chang et al., 2015), keeps the most significant variant of each correlated group. Step 8 uses the within-domain rank instead, with the p-value only breaking ties. PLINK 2 computes allele counts and r²; the selection is in Python.

*Algorithm 6.2. Biology-first LD clumping within domains (Step 8).*

```text
Input:  ranked candidates C with primary domain and within-domain rank (Step 7),
        reference panel R with its pedigree founders, r² threshold t, window w
Output: LD status of every candidate; index SNP, r² and distance for clumped candidates

 1  for each candidate c in C:
 2      if the rsID of c has no record in R:        status(c) ← missing_reference
 3      else if it has more than one record in R:   status(c) ← ambiguous_reference
 4  M ← candidates with exactly one record in R
 5  with PLINK 2, in the founders: count the alleles of each candidate in M and
        compute r² for the pairs of candidates in M that lie within w of each other
 6  for each c in M that is monomorphic or has no observed allele:
 7      status(c) ← unevaluable_reference
 8  E ← pairs of the remaining candidates in M that share a domain and lie within w
 9  stop with an error if any pair in E has no valid r²
10  for each domain d:
11      order the remaining candidates of d by within-domain rank,
            then GWAS Catalog p-value (missing last), then rsID
12      kept ← empty list
13      for each candidate c in this order:
14          if r²(c, k) ≥ t for some k in kept that lies within w of c:
15              status(c) ← clumped; index(c) ← the first such k in kept
16          else:
17              status(c) ← retained; append c to kept
```

Unlike standard clumping, the order is biological with no p-value threshold, candidates are compared only within their domain, a missing r² stops the run, and unevaluable candidates receive their own status. A better-supported SNP at a locus is therefore not represented if it has no unique reference record or its LD cannot be evaluated.

**Panel assembly (Step 9).** Before writing, Step 9 verifies the Step 8 table against its manifest and checks its consistency: known statuses, retained SNPs indexing themselves, r² and distance only for clumped SNPs and within the recorded limits, and each clumped SNP indexed by an earlier retained SNP of its domain. Any violation stops the run. Retained SNPs form the panel; all candidates remain in the audit.

**Effect curation and eligibility (Steps 10 and 11).** Step 10 looks up every Step 7 candidate by rsID in the discovery GWAS, whose checksum must match the trait settings. It records alleles and signed effects (odds ratios as log odds) and drops SNPs with invalid or conflicting records, recording every outcome. Step 11 applies the criteria of Section 5.3 (Choi et al., 2020; Marees et al., 2018). Matching starts from the rsID, which must identify one panel record at the expected position with matching alleles. Cross-build and palindromic variants require an entry in a harmonisation-evidence file. Call rates are computed from dosages exported once by PLINK 2. The second clumping follows lines 10–17 of Algorithm 6.2, except that r² is computed in Python from the dosages, ties are broken by discovery p-value and GRCh38 key, an unevaluable r² excludes the variant instead of stopping the run, and cross-domain LD is only recorded.

**Paired scoring (Step 12).** For individual $i$ and weighting method $m$, the raw score of a model (one trait and domain) is

$$
S_i^{(m)} = \sum_{j=1}^{J} w_j^{(m)} G_{ij} ,
$$

where $G_{ij}$ is the dosage of the counted allele of variant $j$ and $w_j^{(m)}$ the weight of Section 5.4. A missing dosage is replaced by $2\hat{p}_j$, using the reference frequency frozen by Step 11.

*Algorithm 6.3. Paired scoring of the three weighting methods (Step 12).*

```text
Input:  Step 11 checkpoint: models, eligible variants with counted allele, GWAS weight β_j and
        equal weight sign(β_j), scoring samples, reference allele frequencies
        optional, for biological weighting: Step 7 table, Step 2 table, increment α
Output: raw scores per individual, model and weighting method; model summary; manifest

 1  verify every checkpoint file against the Step 11 manifest
 2  if biological weighting is requested:
 3      stop with an error if the Step 7 table differs from the one recorded by Step 11
 4      for each eligible variant j:
 5          k_j ← number of layers among eQTL, pQTL and skin expression with a score above 0
 6          w_bio(j) ← β_j × (1 + α × k_j)
 7  extract the eligible variants and the scoring samples from the reference panel once (PLINK 2)
 8  for each model with at least one eligible variant:
 9      compute all weighted dosage sums in a single PLINK 2 run, one weight column per method,
            replacing a missing dosage by twice the frozen reference frequency
10      stop with an error if PLINK 2 used other variants or samples than those of the model
11      for each sample: record the raw scores and the numbers of observed and imputed loci
12  record every model without eligible variants as skipped
13  stop with an error if the reference files changed during the run
14  publish the checkpoint and its manifest
```

Because the scores of a model share every input except the weights, their differences reflect the weighting alone. The Step 2 table distinguishes absent from unavailable skin-expression evidence. Step 13 standardises each score (Section 5.3), checks it against a recomputation from the dosages and, for the GWAS-weighted and equal-weighted scores, records the differences in standardised score, rank and per-variant contribution.

**Benchmark matching.** The benchmark module scores each published PGS with PLINK 2 using the rules of Section 5.3. A registry records, for each score, its trait and domains, the directions of both scores, the declared weight type and whether it is matched by position. The scoring-file header must match this entry. The three position-matched scores are split and scored one chromosome at a time, and the partial sums are added, so only one chromosome is held in memory.

**Confidence intervals.** The methods are given in Section 5.8. In each bootstrap replicate, one published score and all domain scores compared with it are evaluated on the same resampled individuals. A new generator is seeded for every comparison, so its intervals do not depend on which other comparisons are run; an automated test checks this.

### Notes for 6.4 (delete before submission)

- **Review status (16 December 2026):** rewritten against the code (`filter_gwas_catalog`, `snp_priority_score`, `domain_ranking`, `ld_clumping`, `final_candidate_panel`, `gwas_effects`, `score_eligibility`, `paired_scores`, `score_standardization`, `pgs001897_benchmark`, `scripts/thesis_figures.py`), the saved results, Chapter 5 and Sections 6.1–6.3.
- **References to check:**
  - Choi, Mak & O'Reilly (2020). Tutorial: a guide to performing polygenic risk score analyses. *Nature Protocols* 15:2759–2772. https://doi.org/10.1038/s41596-020-0353-1 (verified via Crossref; new to the thesis, so add it to the reference list).
  - Chang et al. (2015), Marees et al. (2018) and Bonett & Wright (2000) are already cited in Chapter 5.
  - Efron & Tibshirani (1993) is no longer cited in 6.4; the bootstrap is cited in 5.8.
  - The claim that in PLINK's default `--clump` "a clumped SNP never becomes the index of another" and that clumping applies p-value thresholds (`--clump-p1`, `--clump-p2`) comes from the PLINK documentation, not from Chang et al. (2015). Please check it against the PLINK 1.9/2.0 `--clump` documentation, or cite the documentation directly.
- **Facts to verify:**
  - "409 matched associations, each matching a single domain": from `results/01_gwas_associations.tsv` (409 rows, none with more than one tag in `MATCHED_DOMAIN_TAGS`). `results/01_filtered_gwas_snps.tsv` has 267 SNPs, none with more than one domain tag. Check that 409 agrees with the Results chapter.
  - Origin (Table 6.4), from the Git import `8c4e55c` (28 Sep 2026): the import already had whole-word gene matching, substring keyword matching, chunked reading (200,000 rows), `PRIMARY_DOMAIN`/`DOMAIN_TAGS`, deduplication by lowest p-value, the maximum over genes, the global `RANK` and the High/Medium/Low classes (in `final_score.py`, later renamed `snp_priority_score.py`). The import had no association ledger, no multi-SNP table and no check that the Catalog changed during reading. Please check the table against what you know of the earlier workflow.
  - The skin colour and tanning biological runs both point to their trait's own `11_eligibility` checkpoint (checked in their Step 12 manifests).
- **Open decisions:**
  - **Contribution types:** the three-way split (methodological, software, established) is new. It frames "domain-specific SNP selection" as the inherited gene-and-trait rule combined with the new within-domain ranking and its use in clumping. If you see the contribution differently, tell me and I'll adjust the list and Table 6.4.
  - **Domain-order tie-break:** now one clause in Algorithm 6.1 (line 14) and one sentence saying it did not affect any assignment in the reported run. Section 5.3 does not mention it. Decide whether 5.3 should get a matching half-sentence.
  - **Algorithm captions** are placed above the pseudocode, like table captions. Change this if your supervisor treats algorithms as figures (caption below).
- **Implementation and methodology (flagged, code not changed):**
  - `ld_clumping.validate_input` sorts by `DOMAIN_RANK`, `DOMAIN_PERCENTILE` (descending), `SNP_PRIORITY_SCORE` (descending), `GWAS_P_VALUE` and `SNP`. Within one domain, tied ranks always share the percentile and the score, so the two middle keys never change the order. Algorithm 6.2 therefore lists only rank, p-value and rsID. This is not an error, but you may want to state it if an examiner reads the code.
  - The benchmark registry has no separate "matching mode" field: the `position_batches` flag sets both matching by position and allele pair and the processing by chromosome. The draft describes it that way.
  - Module docstrings that disagree with the code: `filter_gwas_catalog.py` calls itself "Step 2.1", refers to "the longevity set" and says "every later step … operates on exactly one row per unique SNP" (Steps 2, 4 and 5 are gene-level). `pgs001897_benchmark.py` handles all nine published scores despite its name.
- **Inconsistencies in other sections (not edited):**
  - 6.5 still says "reading every column as text" and "LD computed by PLINK 2" (the Step 11 r² is computed in Python).
  - 6.7 says "every file read from an earlier step must match the checksum" (not true for all steps; see 6.3).
- **Resolved in this revision:**
  - "The global ranking was replaced by the within-domain ranking": wrong, because `RANK` and `PRIORITY` remain in Step 6. Table 6.4 and the Steps 6–7 paragraph now say which ranking is used downstream.
  - "Memory use independent of the size of the file": corrected (memory grows with the number of matches).
  - "All later steps operate on exactly one row per SNP": corrected (Steps 2, 4 and 5 are gene-level).
  - "Each locus is represented by its best-supported SNP": removed and replaced by a qualified sentence.
  - Steps 10–11: matching is by rsID followed by position and allele checks, not "by GRCh38 position and allele pair". The second clumping is now distinguished from Algorithm 6.2.
  - Algorithm 6.3: the Step 2 table is now an input, biological weighting is optional, and the equation is in `$$` form.
  - Step 13 differences are for GWAS-weighted versus equal-weighted only.
  - Benchmark: chromosome batching applies to actinic keratosis, AST and grip, not to "the three largest".
  - Confidence intervals: Fisher z is primary and the bootstrap additional; order independence is distinguished from statistical independence.
  - The bootstrap test is `test_intervals_do_not_depend_on_other_comparisons` in `tests/test_thesis_figures.py`; it is referred to, not named, so that testing stays in 6.7.

## 6.5. Implementation and Technology Choices

The workflow is written in Python (3.10 or later). The reported analyses used Python 3.13.7 (Section 5.9), although no manifest records the Python version; the automated tests run on Python 3.10–3.12 (Section 6.7). Table 6.5 lists the libraries and tools.

*Table 6.5. Libraries and external tools.*

| Component  | Type             | Permitted versions                  | Recorded in the reported analyses        | Use                                                                                                     |
| ---------- | ---------------- | ----------------------------------- | ---------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| pandas     | Runtime library  | ≥ 2.0, < 3.0                       | 2.3.3 or 2.2.3 (analysis scripts only)   | Table operations in Steps 1–9, 13 and the scripts                                                      |
| NumPy      | Runtime library  | ≥ 1.23, < 3.0                      | 2.5.5 or 2.0.2 (analysis scripts only)   | Perceived-age arrays; correlations and bootstrap                                                        |
| pyarrow    | Runtime library  | ≥ 14.0, no upper bound             | Not recorded                             | Reading GTEx Parquet files (Step 3)                                                                     |
| requests   | Runtime library  | ≥ 2.31, < 3.0                      | Not recorded                             | PubMed and UniProt queries (Steps 4 and 5)                                                              |
| matplotlib | Runtime library  | ≥ 3.6, < 4.0                       | 3.11.2 or 3.10.0 (analysis scripts only) | Figures                                                                                                 |
| pytest     | Development tool | ≥ 8.0, < 9.0                       | –                                       | Automated tests                                                                                         |
| ruff       | Development tool | ≥ 0.6, < 1.0                       | –                                       | Style checks                                                                                            |
| PLINK 2    | External program | Not fixed; required options checked | v2.0.0-a.7.10 (29 Sep 2026), M1 build    | Extraction, allele counts and frequencies, Step 8 LD, dosage export, weighted sums (Chang et al., 2015) |

Steps 10–12, the benchmark and the perceived-age modules use Python's `csv` module instead of pandas. PLINK 2 is not installed with the package; it is found on the system path or through an environment variable (Section 6.6), and its version is recorded in the manifests but not enforced. Steps 8 and 12 and the benchmark check that it supports the options they use, and Step 11 checks that it reports itself as PLINK 2.

**Choice of tools.** The data analysed in detail are small (267 candidates, at most 40 variants per score, 525 samples), but the inputs are large: the GWAS Catalog (about 0.6 GB), the deCODE files (about 29 GB), the genome-wide reference panel and scoring files with up to 6.8 million variants. They are processed on one computer by reading only what each step needs: the GWAS Catalog and deCODE files in chunks, only the required columns of tabular inputs, the variant and scoring files line by line (the position-matched scores by chromosome), and the binary genotypes only through PLINK 2. PLINK 2 reads these genotypes directly and is widely used for LD and scoring (Chang et al., 2015). Hail, scikit-allel and bigsnpr were not evaluated; Hail and bigsnpr would add a Spark or R environment.

**Division of work.** PLINK 2 extracts variants and samples, counts alleles and estimates frequencies, computes the Step 8 r², exports dosages and sums weighted dosages. Python implements candidate selection, evidence, prioritisation, clumping decisions, harmonisation and call-rate filters, the Step 11 frequencies, the r² of Step 11 and the perceived-age comparison, the perceived-age score, standardisation and all statistics.

**Dependency versions.** Each requirement has a lower bound and, except pyarrow, excludes the next major version. The lower bounds are not tested, because the tests install the newest permitted versions. Without a lock file, versions are known only where recorded. The pipeline manifests record only the PLINK 2 version. The main interval script and the sensitivity analysis recorded pandas 2.3.3, NumPy 2.5.5 and matplotlib 3.11.2, but the scoring comparison and the regional decomposition recorded pandas 2.2.3 and NumPy 2.0.2. The analyses were therefore not all run with the same library versions (Section 6.8).

**Storage.** All data are files: tab-separated tables (some gzip-compressed) and JSON settings and manifests, which can be inspected, compared between runs and versioned. Only the GTEx Parquet and PLINK 2 genotype files are binary. File-based storage suits a fixed sequence of steps on one computer, because every intermediate result stays available and can be checked against its checksum.

**Further implementation choices.**

- *Text-preserving reading:* identifiers, alleles and p-values are read as text, without treating "NA" as missing, so they remain unchanged and p-values are not rounded before comparison.
- *Decimal p-values:* double-precision numbers become zero below about 4.9 × 10⁻³²⁴. Six of the 267 candidates had smaller p-values (down to 2 × 10⁻⁹⁴⁶), which would have tied. P-values that decide an order (Steps 1, 8 and 11) are therefore compared as exact decimals.
- *Block-wise hashing:* large files are hashed in 8 MiB blocks, which does not affect the checksum.

### Notes for 6.5 (delete before submission)

- **Review status (16 December 2026):** rewritten against [requirements.txt](../requirements.txt), [requirements-dev.txt](../requirements-dev.txt), [pyproject.toml](../pyproject.toml), the imports in `pipeline/` and `scripts/`, the CI workflow, the saved manifests, Chapter 5 and Sections 6.1–6.4.
- **Software versions (flagged, nothing changed):**
  - **Two library environments.** `results/biological_sensitivity/manifest.json` and `results/thesis_figures/manifest.json` record pandas 2.3.3, NumPy 2.5.5 and matplotlib 3.11.2. These are the versions in the project `.venv`, which runs Python 3.13.7. `results/scoring_comparison/manifest.json` records pandas 2.2.3, NumPy 2.0.2 and matplotlib 3.10.0, and `results/regional_overlap/manifest.json` and `regional_overlap_1mb/manifest.json` record pandas 2.2.3 and NumPy 2.0.2. These match exactly the Anaconda installation on this computer (`/opt/anaconda3`, Python 3.13.5). This suggests that the scoring comparison and the regional decomposition were run with the Anaconda interpreter, not with the project environment. Please confirm. If so, the statement "Python 3.13.7" in 5.9 holds only for part of the analyses.
  - **Possible relevance:** point estimates (Spearman ρ, z-scores) should not depend on these versions. The bootstrap intervals might. NumPy does not guarantee that `Generator` methods return the same random stream in every version (NEP 19), so the intervals of the scoring comparison (NumPy 2.0.2) may not be reproduced exactly with NumPy 2.5.5, even with the same seed. Rerunning the scoring comparison in the project environment would show whether this matters. That is a new analysis, so I have not done it.
  - **Not recorded:** no manifest records the Python version, or the library versions of Steps 1–13 and of the benchmarks (pandas is used in Steps 1–9 and 13). The pyarrow and requests versions are not recorded anywhere.
  - **PLINK:** all PLINK manifests record "PLINK v2.0.0-a.7.10 M1 (29 Sep 2026)". "M1" is the Apple Silicon build. The table keeps "M1 build" so that it matches the manifests.
  - **pyarrow ≥ 14.0** has no upper bound, unlike the other runtime libraries. That is a dependency-configuration inconsistency, not changed.
  - **Lower bounds untested:** CI installs the newest permitted versions on Python 3.10–3.12. The lower bounds (for example pandas 2.0, NumPy 1.23) have never been tested.
- **Consistency with other sections:**
  - 5.9 says "The documented environment for the reported analyses comprised Python 3.13.7". If the Anaconda finding is confirmed, 5.9 needs a half-sentence. Not edited.
  - 6.8 ("The manifests of the analysis scripts record the library versions …") is consistent. It could add that two scripts recorded different versions. Not edited.
  - 6.3 describes the table-reading rules in detail; 6.5 now gives only a short summary and refers to it.
- **Facts used in the text (from the saved results and the data folder):**
  - 6 of 267 Step 7 candidates have a GWAS Catalog p-value that becomes 0.0 as a float; 7 lie below the smallest normal double; the smallest value is 2E-946.
  - At most 40 eligible variants in one Step 12 model (from the `model_summary.tsv` files).
  - Data sizes: GWAS Catalog file 577 MB; `data/pQTL` 29 GB (33 files); published scores up to 6,794,567 variants (PGS020001).
- **Open question (still open), why pandas plus PLINK 2:** the paragraph "Choice of tools" is my wording, based on the data sizes and on PLINK 2 being standard. Please check that it reflects your actual reasons, or replace it with one sentence of your own. Hail, scikit-allel and bigsnpr are described as "not evaluated", which is what the repository shows.
- **Resolved in this revision:**
  - "pandas for all tables": corrected (Steps 10–12, the benchmark and perceived age use the `csv` module).
  - "PLINK 2 for all operations on genotype files" and "LD computed by PLINK 2": corrected (the Step 11 and perceived-age r², the Step 11 allele frequencies and the perceived-age score are computed in Python from exported dosages).
  - "The data processed in Python are small": corrected (small analysis sets, large inputs).
  - "Bounded version ranges" and "lower bound is the oldest version the code is meant to run with": corrected (pyarrow is unbounded; the lower bounds are untested).
  - "Flat files can be opened with any text editor": corrected (Parquet and PGEN are binary).
  - "Reading every column as text": narrowed, with a reference to 6.3.
  - "Smallest number about 10⁻³⁰⁸": corrected (normal versus subnormal range).
  - The LD bullet was removed from the list of choices; LD is covered once, in the division of work.
  - NumPy is declared explicitly in `requirements.txt` and `pyproject.toml` (`numpy>=1.23,<3.0`).

## 6.6. User Interface and Configuration

The system is operated from the command line, without a graphical interface or notebooks. The main workflow runs through the runner; the benchmarks, the perceived-age comparison and the follow-up analyses are separate commands. Complete commands are given in the README.

**Running the workflow.** `run_pipeline.py` runs a contiguous range of steps, by default Steps 1–9 for all domains. `--start-from` and `--stop-after` select the steps, `--domains` restricts Step 1 to some domains, and `--no-cache` queries PubMed and UniProt anew. A run starting at a later step uses the existing outputs in the results folder, whose locations follow the configuration module or environment variables.

**Trait-specific scores.** Steps 10–13 run for one trait at a time, each into a new output directory (`--effects-output`, `--eligibility-output`, `--scores-output`, `--standardization-output`). `--score-config` names the Step 10 settings that identify the discovery GWAS; without it, Step 10 only produces a coverage audit. `--eligibility-config` optionally overrides the Step 11 defaults. `--effects-input`, `--eligibility-input` and `--scores-input` start from existing checkpoints, so a step can be repeated without its predecessors. `--biological-evidence`, which takes the Step 7 and Step 2 tables, adds the biologically weighted score in Step 12 and is accepted only when Step 12 is run. The following command illustrates a complete run for skin colour with biological weighting and the PGS001897 benchmark; it is not the historical command of the reported results, which are documented by their manifests.

```bash
cfg=data/skin_colour_benchmark
run=results/scores/skin_colour_example
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config "$cfg/gcat_skin_colour_settings.json" \
  --eligibility-config "$cfg/gcat_skin_colour_eligibility.json" \
  --effects-output "$run/10_effects" \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --biological-evidence \
      results/07_domain_normalized_ranked_snps.tsv \
      results/02_skin_expression_scores.tsv \
  --pgs001897-output "$run/pgs001897"
```

**Benchmarks and follow-up analyses.** The runner options `--pgs001897-output` and `--pgs001937-output` are shortcuts for the two pigmentation benchmarks. The benchmark module is the general interface for all nine registered scores: it takes a Step 13 checkpoint (`--standardized-input`), a new output directory (`--output`) and a score identifier (`--score-id`), optionally another copy of the scoring file (`--score-file`); `--summary-root` rebuilds the summary of all benchmarks. The perceived-age comparison takes the summary statistics, chain file, reference panel and an output directory. The analysis scripts read the stored results; their options set the output folders and, where relevant, replicates, seed, increments or window.

**Configuration.** Table 6.6 shows where each kind of setting is kept and whether it is recorded.

*Table 6.6. Configuration levels.*

| Level                                         | Main settings                                                                                                                                                           | How they are changed                         | Recorded in manifests                            |
| --------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------- | ------------------------------------------------ |
| Configuration module (`pipeline/config.py`) | Domain genes and keywords, PubMed terms, Reactome pathways, evidence tiers, priority weights and classes, default paths, LD settings                                    | Editing the module                           | No; they depend on the code version              |
| Module constants                              | Biological increment; benchmark registry; perceived-age thresholds, LD and bootstrap settings; PubMed request interval                                                  | Editing the module                           | Partly (increment and perceived-age settings)    |
| Environment variables                         | Data, results and cache folders; Step 1–9 files; PLINK 2 executable; reference panel and build; LD threshold and window; NCBI API key                                  | Setting the variable                         | Where used (Steps 8 and 11)                      |
| Per-trait settings files (JSON)               | Step 10: discovery GWAS, build, effect type, effect file and checksum, verification. Step 11: reference panel, call rates, LD settings, samples, harmonisation evidence | `--score-config`, `--eligibility-config` | Yes, with the file checksum                      |
| Command-line options                          | Steps, domains, cache use, checkpoints, biological weighting, benchmarks; script options                                                                                | On each call                                 | Partly; `--domains` and `--no-cache` are not |

Most scientific choices of Steps 1–7 are in the configuration module, but the increment, the perceived-age settings and the benchmark registry are in their own modules. Steps 1–7 write no manifest, so their settings can be traced only through the code version.

**Extending the system.** A new trait can be scored without code changes if its discovery GWAS provides additive per-allele effects (beta, log-odds or odds ratio) on GRCh37 or GRCh38: a settings file and a curated effect extract with its checksum are sufficient. A new published benchmark requires a registry entry and possibly new matching logic, so it cannot be added simply through `--score-file`.

**Overwriting.** Steps 1–9 replace their files on rerun. Steps 10–13, the benchmark module and the perceived-age comparison refuse existing output directories. The analysis scripts replace an output folder only with `--replace` and only if the same script wrote it.

**Limitations.** The domain definitions, evidence tiers, priority weights, biological increment of the main workflow and benchmark registry can be changed only by editing the code, so alternatives such as other priority weights cannot be tried from the command line. Only the increment can be varied without editing, through the sensitivity script (Section 5.8).

### Notes for 6.6 (delete before submission)

- **Review status (16 December 2026):** rewritten against `run_pipeline.py` (`--help` and `_validate_range`), `pipeline/config.py`, the module constants, the settings files in `data/*/`, the CLIs of the benchmark module, `pipeline/perceived_age.py` and the four scripts, the README, the saved manifests, Chapter 5 and Sections 6.1–6.5. The example command was checked by reading the code, not run.
- **Example command:**
  - The README example plus `--biological-evidence results/07_domain_normalized_ranked_snps.tsv results/02_skin_expression_scores.tsv`, with the paths shortened by a `cfg` variable so the lines fit on A4 (longest line under 60 characters).
  - Why it should work: Step 11 reads `results/07_domain_normalized_ranked_snps.tsv` (the default `STEP7_OUTPUT`), so Step 12's check that the Step 7 table matches the checksum recorded by Step 11 passes. The PGS001897 runner option goes through the same benchmark code, which adds the biological method when Step 13 has a biological score. This requires the reference panel to be linked into `European GRCh38 reference panel/input/`, as the README describes, and the output folders not to exist yet.
  - If you prefer the README's command unchanged (without biological weighting), say so; the surrounding sentence would then need to say that it produces only the GWAS-weighted and equal-weighted scores.
- **README and implementation (flagged, nothing changed):**
  - Terminology: the `--domains` help text, the README (lines 4, 210 and 391) and several module comments speak of "longevity domains", whereas the thesis speaks of domains of skin ageing. This may be intentional; check that the wording is consistent.
  - The README example produces no biological score, but the README does not say so next to it. The sentence before it ("Use `--biological-evidence` …") is correct.
  - The README does not mention that Steps 1–9 overwrite their outputs in `results/`, or that `--effects-input` is repeatable.
  - `pubmed_client.py` still calls itself "Step 2.4a" in its docstring.
- **Implementation details worth knowing (flagged, nothing changed):**
  - `perceived_age_comparison.py` defines its own `LD_R2 = 0.2` and `WINDOW_KB = 500` instead of reading `config.LD_R2_THRESHOLD`/`LD_WINDOW_KB`. Changing the environment variables would therefore change Steps 8 and 11 but not the perceived-age clumping. The values agree in the reported run and are recorded in the perceived-age manifest.
  - The benchmark module infers a missing other allele from the PGS Catalog's Ensembl column only for non-pigmentation scores (`inferred_other = benchmark.primary_domain != "pigmentation"`). This is one example of format logic tied to the registry, which is why the text says a new benchmark "possibly" needs further logic.
  - The benchmark CLI uses PGS001897 when `--score-id` is omitted, writing the older agreement format. The text does not mention this default.
  - `make clean` deletes `.cache`, the local PubMed and UniProt cache. That is not mentioned anywhere in the thesis.
- **Makefile:** the "Setup" paragraph has been removed, as requested. Section 6.8 describes installation with `pip` and does not mention the Makefile. Decide whether 6.8 should get one sentence on it (not edited).
- **Consistency:**
  - 6.2 (seven traits in one Step 12 run; second runs for skin colour and tanning) and 6.4 (the registry, the Step 7 checksum check) are consistent with the new text.
  - 5.9 lists the settings that are recorded; the "Recorded in manifests" column of Table 6.6 agrees with it.
- **Resolved in this revision:**
  - "Every threshold and weight defined once in one place": corrected (module constants and Step 11 defaults).
  - "Everything that differs between traits is outside the code" and "a trait can be added by writing a new settings file": narrowed. A new benchmark needs a registry entry in the code.
  - "A previous result cannot be lost by repeating a command": narrowed (Steps 1–9 overwrite their outputs).
  - "Apart from the paths, PLINK 2 and the LD parameters, settings can be changed only by editing `config.py`": corrected (JSON settings, module constants, script options).
  - The example is now described accurately and marked as not the historical command.
  - The two benchmark routes are presented as a shortcut and the general interface.
  - The note on the analysis scripts refusing to replace folders they did not write has been checked: all four scripts compare the `generator` field in the existing manifest.

## 6.7. Software Testing and Verification

The implementation was checked by automated tests on small inputs with known results, by validation checks that run on the real data at every execution, and by rerunning and comparing results after each correction. These checks address whether the software behaves as specified, not the biological validity or predictive accuracy of the scores (Chapter 5).

**Automated tests.** The suite comprises 433 pytest tests in 21 files, mostly organised by module. Most tests build their inputs inside the test, so the expected result is known exactly. Three small fixture files imitate the formats of the GWAS Catalog, the Human Protein Atlas and Reactome, with some real identifiers but invented values. Table 6.7 groups the tests.

*Table 6.7. Kinds of automated tests.*

| Kind                       | What is checked                                                                                            | Example                                                                                                                                                 |
| -------------------------- | ---------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Unit tests                 | Parsing, evidence tiers, ranking, weights, statistics                                                      | A keyword matches whole words only; tied scores share a rank; the Fisher-z interval matches its closed form at ρ = 0                                   |
| Edge cases                 | Malformed or ambiguous inputs are rejected or recorded                                                     | Missing columns, invalid p-values, multi-SNP records, palindromic alleles, monomorphic variants, missing r²                                            |
| Integration tests          | Steps 10–13 and the benchmark in sequence on synthetic effects and a six-sample synthetic reference panel | Step 12 scores equal a hand calculation; a modified checkpoint is rejected                                                                              |
| Runner tests               | Steps are called in order with the right options (mostly with stand-ins)                                   | The default run stops after Step 9; a benchmark option is rejected without Step 13                                                                      |
| Web services               | Stand-ins return predefined responses or failures                                                          | A cached answer avoids a new request; a failure is recorded and not cached                                                                              |
| Determinism and regression | Identical results on repetition; corrected behaviour does not return                                       | Clumping is independent of row order; adding comparisons does not change a bootstrap interval; the stored Step 8 result gives the reported panel counts |

No automated test runs the complete workflow on the original data, and the stand-ins test the handling of web responses, not the services themselves. On the computer that produced the results (Python 3.13.7, PLINK v2.0.0-a.7.10), all 433 tests passed and ruff reported no issues; without PLINK 2, 412 passed and 21 were skipped (confirmed on 16 December 2026).

**Continuous integration.** GitHub Actions runs the tests and the style check on Python 3.10–3.12 for every push to the main branch and every pull request targeting it. PLINK 2 and the large databases are not installed there, so the 21 PLINK 2 tests are skipped.

**Validation in the code.** Problems with real inputs lead to one of three outcomes:

- *The run stops* for malformed or inconsistent input: missing columns, duplicates, invalid values, a contradictory genome build, a changed checksum, reference genotypes changing during a run, PLINK 2 using other variants or samples, a missing Step 8 r² or an inconsistent Step 8 table. Checksums are verified in Steps 9–13 and the benchmarks, not in Steps 1–8 (Section 6.3).
- *An item is excluded and recorded* when it fails a criterion, such as harmonisation, reference matching or call rate.
- *A value is kept with a status* when it should not remove the candidate: invalid p-values rank last, failed web requests score 0 and are marked, and candidates without a unique reference record keep their own status.

**Corrections and regression tests.** The correction log (Appendix X) covers implementation errors (such as substring keyword matching and multi-SNP records), method changes (domain-specific pathways, revised eQTL and pQTL rules) and one data extension (from 11 to 33 deCODE files). Each of the four code changes was committed with new or revised tests. After each change, the affected steps were rerun and the numbers of candidates and panel SNPs recorded, and for the two Step 3 changes also the effect on benchmark agreement.

**Checks in the analyses.** The analysis scripts stop if they do not reproduce the stored pipeline outputs (Section 5.5). For example, the sensitivity analysis must reproduce the GWAS-weighted score exactly at increment 0 and the stored agreement within 10⁻¹² at the default increment.

**Limitations.** Test coverage was not measured. Python 3.13 and the PLINK 2 tests were run only locally. The constructed inputs cover anticipated cases but cannot represent every input that the real resources may contain.

### Notes for 6.7 (delete before submission)

- **Review status (16 December 2026):** rewritten against the test suite, `.github/workflows/ci.yml`, the GitHub Actions run history (`gh run list`), `docs/corrections.md` and its commits, the analysis scripts, Chapter 5 and Sections 6.1–6.6.
- **Test results confirmed on 16 December 2026** (project `.venv`, Python 3.13.7, PLINK v2.0.0-a.7.10 M1):
  - `pytest`: 433 collected, 433 passed. `ruff check .`: all checks passed.
  - With PLINK 2 removed from `PATH`: 412 passed, 21 skipped. The skips are in `test_paired_scores.py` (9), `test_pgs001897_benchmark.py` (6), `test_score_standardization.py` (4), `test_score_eligibility.py` (1) and `test_ld_clumping.py` (1). Twenty of them skip through the shared helper `make_reference` in `test_score_eligibility.py`. The earlier note ("20 in test_score_eligibility") referred to the helper, not to where the tests are.
  - 21 test files (excluding `__init__.py` and `conftest.py`). The largest are `test_ld_clumping.py` (113), `test_final_candidate_panel.py` (69) and `test_filter_gwas_catalog.py` (66).
- **CI history:** the workflow has existed since the import on 28 Sep 2026 (`8c4e55c`). The most recent run on `main` (merge of PR #12, 16 Dec 2026) passed. Earlier failures: one push to `main` on 1 Oct 2026, and six runs of the Step 9 pull request in November/December, which was later fixed. The text does not claim that every commit was tested.
- **Corrections and regression tests (checked in Git):**
  - Domain-specific pathways: `552817a`, with changes to `test_pathway_evidence.py`.
  - Multi-SNP records and whole-word keywords: `6724f15`, with new tests in `test_filter_gwas_catalog.py` (for example `test_haplotype_record_is_supplementary_only`, `test_keyword_does_not_match_inside_a_longer_word`).
  - eQTL/pQTL: `25c8d6f` and `5b9e069`, with new tests in `test_eqtl_pqtl.py` (for example `test_pqtl_requires_genome_wide_significance`, the indel-anchor cases).
  - Expanded deCODE files: `e3e4732` changes only data and results, no code and no tests.
  - The draft therefore says "each of the four code changes was committed together with new or revised tests", not "a test was added for each correction". The log covers Steps 1–9 only; changes to Steps 10–13 during development are not logged in the same way.
  - Classifying the changes as errors, methodological changes and a data extension is my reading of `docs/corrections.md`. Domain-specific pathways and the eQTL/pQTL rules could also be called corrections of a design flaw. Please confirm the wording.
- **Fixtures (correction to the earlier draft):** `tests/fixtures/` does not contain samples of the real resources. The files are hand-written in the real formats, with invented studies ("Test study A"), invented positions and accessions (`UNIPROT_GSTP1`, `rs9999999`) and some real identifiers (rs1695/GSTP1, rs7903146/TCF7L2). The text now says so.
- **Exact versus tolerance checks (`scripts/`):**
  - `biological_sensitivity.py`: increment 0 against the weighted score uses `np.array_equal` (exact). The pipeline biological ρ is reproduced within 1e-12.
  - `regional_overlap.py`: the weighted scores are reproduced within 1e-9, and the variants inside the windows must match the original audit by identity.
  - `scoring_comparison.py`: dosages are recovered within 1e-6 and ρ within 1e-4.
  - The perceived-age comparison reproduces ρ within 1e-12.
- **Not tested (flagged, nothing changed):**
  - `scripts/regional_overlap.py` has no test file of its own; its functions are tested in `test_scoring_comparison.py` (windows, filtered score file, used-variant audit, identity check).
  - No test checks that `--biological-evidence` is rejected when Step 12 is not part of the run (the check exists in `run_pipeline.py`).
  - `test_current_step_eight_snapshot_regression` depends on the stored `results/08_domain_ld_clumped_snps.tsv`. It will fail by design if Step 8 is rerun with different results, so it must be updated whenever the panel changes.
- **Open, unchanged from before:**
  - Python 3.13 is not in the CI matrix.
  - Coverage is not measured: there is no `pytest-cov` or coverage configuration in the repository.
  - Both are stated once, as limitations, and the code was not changed.
- **Resolved in this revision:**
  - "Every file read from an earlier step must match the checksum": corrected (Steps 9–13 and the benchmarks only; Steps 1–8 do not verify).
  - "Sampled from the real resources": corrected (hand-written fixtures).
  - "A test was added for each correction": replaced by the evidence-based wording.
  - "On every change submitted to the main branch": replaced by "every push to the main branch and every pull request", tested at the pushed state.
  - The absence of Python 3.13 and PLINK 2 from CI is now stated only once, in the limitations; the CI paragraph gives just the facts of the environment.
  - The three outcomes of validation (stop, exclude and record, keep with a status) are now separated.
  - The test file name `test_pgs001897_benchmark.py` is not mentioned in the text.

## 6.8. Packaging, Documentation, and Reproducible Execution

The workflow is distributed as a Git repository and runs from its top-level folder. The repository contains the code, tests, documentation, settings, curated effect extracts and reported results (Section 5.9.1), but not the raw inputs, reference genotypes, published scoring files or large intermediate files.

**Installation.** A virtual environment with Python 3.10 or later is created and the dependencies are installed from the requirements file; a second file adds the test and style tools. The Makefile provides shortcuts for installation, tests, style check and Steps 1–9. `pyproject.toml` records the package metadata and dependency ranges but no build configuration, so installation as a package is neither documented nor tested. PLINK 2 is installed separately (Section 6.6).

**External data and reference panel.** The raw inputs (Section 5.9.1) are placed in the data folder under the names given in the README or named through environment variables. A shell script prepares the reference panel from three PLINK 2 resource files: it extracts the 633 European individuals, checks their identifiers and populations, validates the fileset and writes counts. The checksums of the prepared files are stored, so a rebuilt panel can be compared with the one used, but the original downloads cannot be authenticated as a particular release.

**Documentation.** The documentation is kept as Markdown files (Table 6.8).

*Table 6.8. User documentation in the repository.*

| Document                  | Location                    | Content                                                                                                                       |
| ------------------------- | --------------------------- | ----------------------------------------------------------------------------------------------------------------------------- |
| README                    | Repository root             | Layout, setup, input data, reference panel, commands for Steps 1–9, one trait example, analysis scripts, tests, main results |
| Benchmark guides          | `data/*/README.md` (four) | Discovery GWAS, published score, effect extraction and checks, commands per trait                                             |
| Method notes              | `docs/` (four)            | Prioritisation, LD clumping, panel assembly, benchmark confidence intervals                                                   |
| Correction log            | `docs/corrections.md`     | The five changes to Steps 1–9, with counts before and after and the commits                                                  |
| Reference panel guide     | Reference panel folder      | Origin, preparation, audit files, checksum check                                                                              |
| Docstrings and `--help` | Modules and scripts         | Purpose, inputs, outputs, options                                                                                             |

The README is the entry point and refers to the benchmark guides for the other traits. The documentation is not yet consistent with the code and the thesis in every detail; the known discrepancies are listed for correction before submission.

**Versioning.** Code and results were tracked with Git and hosted on GitHub. The package version 1.0.0 is not linked to a commit, and no release tag or archive exists. Because code and results share the repository, the history shows which committed code was current when a result was committed, but not that the result was produced with exactly that code. The version used for this thesis is [release tag or commit, and DOI if archived; to be determined] (Section 5.9.1).

**Reproducing the results.**

1. Install the environment and PLINK 2, obtain the raw inputs and prepare the reference panel.
2. Run Steps 1–7.
3. Run Steps 8–9 for the domain candidate panel.
4. For each of the nine traits, run Steps 10–13 and the benchmark with the commands in its guide. Seven traits use biological weighting in the same run; for skin colour and tanning, Steps 12–13 are run a second time with biological weighting from the same Step 11 checkpoint.
5. Rebuild the benchmark summary.
6. Run the analysis scripts: intervals and figures, sensitivity analysis, lead-SNP and top-k comparison, and regional decomposition at 500 kb and 1 Mb.
7. Run the perceived-age comparison.

A reproduction should write to new folders: Steps 10–13, the benchmark and the perceived-age comparison require new output directories, the scripts overwrite only with `--replace`, and the Steps 1–9 results folder can be redirected. The stored manifests contain absolute paths of the original computer, so the benchmark module, the sensitivity analysis and the regional decomposition need checkpoints produced on the new computer; the decomposition also needs benchmark audits that are mostly not stored. The interval script and the lead-SNP comparison read only stored tables through relative paths.

Steps 6–9 can be rerun from the stored evidence tables of Steps 2–5, which reproduces the reported ranking and panel. A full rerun of Steps 1–5 at a later date may give different evidence and rankings, because the databases change, their versions were not recorded, and the query cache is not stored.

**Checking a reproduction.** A matching checksum shows that a file is byte-identical to the reported one, but checksums are not recorded for every file (Section 6.3). Byte identity is also stricter than agreement: manifests of equivalent runs differ in paths, logs and versions while the result tables may agree. The bootstrap is repeatable under the same software; with other library versions, intervals may differ slightly.

**Limitations.** The analysis needs several commands spread across four guides, with no single reproduction script. Dependencies are specified as version ranges without a lock file, and the saved analyses record different library versions (Section 6.5). No container captures the operating system, Python, dependencies and PLINK 2 together. Further limitations are the absolute paths in stored checkpoints, the unstored benchmark audits, the unrecorded data versions and the missing release identifier. The stored records allow most results to be traced to their inputs and settings, except where nothing was recorded, notably in Steps 1–7, but exact repetition depends on obtaining the same data and software.

### Notes for 6.8 (delete before submission)

- **Review status (16 December 2026):** rewritten against the README, the four benchmark guides, `docs/`, the reference-panel folder, `Makefile`, `pyproject.toml`, `requirements*.txt`, `.gitignore`, `git tag`/`gh release list`, the saved manifests, Chapter 5 and Sections 6.1–6.7. Nothing was run except read-only checks; the checksum check of the local reference panel passed (`shasum -a 256 -c SHA256SUMS`: all three files OK).
- **Your decision:** the current implementation and its limitations are documented. No reproduction script, lock file, container, tag or release was created.
- **Issues that block an independent reproduction (should be resolved or stated before submission):**
  1. **Absolute paths followed by later steps.** The Step 11 manifests record the reference files as absolute paths (`/Users/michelepfister/…/European GRCh38 reference panel/input/1000G_EUR_hg38.*`), and the Step 13 manifests record `step11_checkpoint` and `step12_checkpoint` as absolute paths. The following code follows these paths:

     - `paired_scores._reference_snapshots`, used by Step 12 from a stored Step 11 checkpoint and by `scripts/biological_sensitivity.py`;
     - `pgs001897_benchmark.run_benchmark` (`Path(step13["step11_checkpoint"]).resolve(strict=True)`), used by the standalone benchmark and by `scripts/regional_overlap.py`;
     - `score_standardization` when no `--eligibility-input` is given;
     - `regional_overlap.py`, which also opens `manifest["score_path"]`, the absolute path of the published scoring file.

     On another computer, or in a copy at another location, these steps fail on the stored checkpoints. A full rerun into new folders works, because the new manifests record the new paths. Options: state it, as the draft does, or make the code resolve paths relative to the checkpoint (a code change, not made).
  2. **Benchmark audits not in Git.** `.gitignore` excludes `results/scores/*/benchmarks/*/variant_audit*.tsv.gz`, so 7 of the 10 benchmark folders have no audit in a fresh clone (only tanning, skin colour and perceived age are tracked). `regional_overlap.py` reads them, so the regional decomposition needs the benchmarks rerun first.
  3. **The guides' commands write into the existing result folders** (for example `run=results/scores/ease_of_tanning`). In a fresh clone these commands fail, because the folders exist. An independent reproduction needs other run folders, and the summary and analysis scripts then need `--scores-root` pointing to the new root. The README does not explain this.
- **Optional future improvements:** a single reproduction script; a lock file or environment file; a container; adding the benchmark audits as a release asset; relative paths in manifests.
- **Documentation discrepancies (flagged, nothing changed):**
  - Reference-panel layout: the README says to keep the prepared files in `output/` and link them into `input/`. The reference-panel README says the local `output/` files are symlinks into `input/`, and that is the local state (the prepared files are in `input/`, where raw downloads are also meant to go). Both layouts work for the code, but the two documents describe opposite directions.
  - README: "Haworth et al. (2020)" for the perceived-age study (the thesis cites Roberts et al., 2020), "longevity domains", and "nine traits in 10 comparisons" without the primary/sensitivity split.
  - `docs/biological_prioritization.md` (pQTL proteins) and `docs/benchmark_confidence_intervals.md` (bootstrap and Bonferroni wording), as flagged in Chapter 5.
- **Inconsistency with other sections (not edited):**
  - 5.9.1 says the repository contains "small sampled and synthetic test data". According to 6.7, the fixtures are hand-written files in the real formats, not samples.
  - 5.9.1 lists "the variant-matching audits of the benchmarks" as excluded, which agrees with this section; three small audits are tracked.
- **Facts used:**
  - `pyproject.toml` has no `[build-system]`.
  - Makefile targets: `venv`, `install`, `install-dev`, `test`, `lint`, `run` (Steps 1–9) and `clean` (which also deletes `.cache`).
  - No tag and no GitHub release exist.
  - Four method notes plus the correction log in `docs/`.
  - The reference-panel guide is `European GRCh38 reference panel/output/README.md`.
  - The second biological runs are documented only in `data/skin_colour_benchmark/README.md`.
- **Question:** the review bullet mentioned run times (about 18 minutes for the sensitivity analysis, about 5 minutes per regional run). They are not recorded anywhere, so they are left out.
- **Resolved in this revision:**
  - "Every input and output file identified by a checksum": corrected.
  - "Bootstrap intervals reproduced exactly": corrected to repeatable under the same software conditions.
  - "These limitations do not affect traceability; every result is stored with its input checksums and parameters": replaced by a balanced statement.
  - "The README contains the commands for every step and analysis": corrected (benchmark guides, `--help`).
  - "The correction log lists every change": narrowed to changes that altered the results of Steps 1–9.
  - "Code version of each result can be identified from Git": qualified.
  - The PR-number and CI sentences were removed (CI belongs in 6.7).
  - The Makefile, removed from 6.6, is now mentioned once here.

## 6.9. Use of AI tools

AI tools supported the implementation, the documentation and the drafting of parts of this thesis (Table 6.9). Responsibility for the analytical decisions, code, results and text remained with the author.

*Table 6.9. AI tools used in this thesis.*

| Tool                        | Model           | Period of use                  | Use                                                                                                                                       |
| --------------------------- | --------------- | ------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------- |
| Claude Code (Anthropic)     | Claude Opus 5.5 | 6–16 December 2026            | Implementation, tests, reruns of analyses, documentation, and drafting and revision of Chapters 5 and 6                                   |
| GitHub Copilot coding agent | Not recorded    | 16 November – 6 December 2026 | Three changes: a compatibility fix with input checks in the domain ranking, updated test expectations, and formatting for the style check |
| Codex (OpenAI)              | Not recorded    | [period]                       | [use]                                                                                                                                     |

The periods are taken from the co-author entries in the Git history. [Add any use that is not recorded in the Git history.]

**Code and analyses.** Claude Code worked in the repository at the author's request. It is named as co-author of 29 of the 62 non-merge commits in the main history (6–15 December 2026); four further commits on 16 December were prepared with it but carry no co-author entry. Its work included new analyses and checks (the additional benchmark traits, the sensitivity analysis, the perceived-age comparison, the strongest-SNP baseline, the regional decomposition and the bootstrap intervals), the corrections of Steps 1 and 3 with the resulting reruns, tests for these changes and the documentation. The Copilot coding agent added input checks to the domain ranking and a compatibility module between Steps 6 and 7 that was later removed, updated test expectations after a data refresh, and reformatted code for the style check. [Describe what Codex was used for.]

**Thesis text.** Claude Code drafted Chapters 5 and 6 section by section from the review notes, the author's answers, the code, the results and the Git history, and revised them in later review rounds. The author reviewed and revised the drafts and decided what was kept. [Confirm. State whether AI tools were used for any other chapter, for figures, for language editing only, or not at all.]

**Verification.** AI output was checked like other code and text (Section 6.7). Code passed the tests and style check locally and in continuous integration, and the corrections and new analyses were committed with tests. After each correction, the affected steps were rerun and the effects recorded in the correction log, and the analysis scripts check that they reproduce the stored outputs. Statements in the text were checked against the code, results and Git history, which uncovered errors in the code documentation and in the AI-generated drafts themselves. For example, the documentation claimed that all three weightings always run, and one draft described a runner test that does not exist. References were checked against the original publications. [Confirm.]

**Responsibility.** The author made the scientific decisions: the domains, genes and keywords, the evidence layers, thresholds and weights, the benchmark traits and scores, and the interpretation of the results. The AI tools carried out tasks within these decisions and proposed changes, which the author accepted, changed or rejected.

[Declaration as required by the institution: wording, form or appendix, to be added once confirmed.]

### Notes for 6.9 (delete before submission)

- **Review status (16 December 2026):** checked against the Git history of `origin/main` after the PR #12 merge (`b4a8f99`), the co-author entries, the diffs of the Copilot commits, `docs/corrections.md`, the test files, the revised Section 6.7 and `Thesis doc/N_AA_Writing_student_assignments.pdf`.
- **Facts corrected in the draft:**
  - *Commit counts:* 62 non-merge commits, not 61. Four commits from 16 December have no co-author line, not three: `b5cd7c1`, `b879c37`, `68d25fa` and `7a5bc0c`. All four were made with Claude Code in this conversation. The 29 commits that name Claude as co-author were made between 6 and 15 December. **The counts will change with every further commit. Recount them before submission** (`git log --no-merges --oneline main | wc -l`).
  - *Copilot:* the earlier draft described all three changes as small CI fixes. `41bf992`, however, changed Step 7 behaviour: it added input checks and changed how missing scores are ranked in `domain_ranking.py`. It also added a compatibility module, `pipeline/final_score.py`, which was removed in `5b9e069`. The other two commits update test expectations and documented counts (`6396052`), and reformat code for Ruff (`238cb58`). The row and the sentence now say so.
  - *Verification:* the earlier "checked against the manifests" overstated what was done. Section 6.7 says that manifests are recorded but only selectively verified, so the bullet now describes the reruns, the correction log and the reproduction checks in the scripts. Every correction and analysis commit made with Claude Code contains test changes (checked commit by commit). The 1 Mb run, `cf2b870`, is a data run with no code change.
  - *Example of a wrong draft statement:* added from this review round. The 6.7 draft described a runner test, rejecting an option that requires Step 12, that does not exist. It was replaced before 6.7 was finalised.
  - *Corrections of "Steps 1 and 3":* this is accurate for Claude Code. The Step 5 change (domain-specific pathways) was committed in `552817a` on 3 December without a co-author line.
- **Codex:** the only trace is a local checkpoint, `refs/codex/turn-diffs/...`, from 16 December. It points to a snapshot of the working tree, not to a commit, and records no model or task. That snapshot contains the uncommitted Chapter 5 revisions, `Thesis doc/figures/Figure_5_1_*` and the ZHAW guide. It does not show which tool changed them. Fill in the row and the sentence, or remove Codex from the table if you did not use it for thesis work.
- **Figure 5.1:** the files in `Thesis doc/figures/` (16 December, 02:12) were not created by Claude Code in this conversation. If an AI tool made or helped make them, add that to the table. "for figures" was added to the bracket for this reason.
- **Earlier use:** commits before 6 December carry no AI co-author line apart from Copilot's. Whether AI tools were used without such a line is not recorded. Add it if so.
- **Institution's requirements (found, not resolved):** `N_AA_Writing_student_assignments.pdf` (version 5.1.x) requires a signed Statement of Authorship (Selbstständigkeitserklärung) with every assignment. For AI it refers to a separate ZHAW information sheet, "Use of generative AI for graded assignments", which was added in version 5.0.0 (15 January 2024). It also refers to the LSFM and degree-programme rules on StudiWeb. Neither is in the repository, so the required wording, form and placement of an AI declaration are still open. The placeholder stays. `ZHAW_Methods_Writing_Guide.md` contains no AI rules.
- **Things only you can confirm** (bracketed in the draft): the Codex row; other chapters, figures or language editing; reference checking; and that you reviewed and revised the drafts. That last sentence is now bracketed with "[Confirm.]".
- **Floriel:** left out, as you asked.
- **Model naming:** Claude Code is the tool and Claude Opus 5.5 the model, as recorded in the commits.
