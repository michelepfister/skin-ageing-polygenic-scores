	

# 6. System Design and Implementation

Describe the tool or pipeline you developed, how it works, and the reasoning behind its design.

> Key for the review bullets below: **Cover** = content to write; **Files** = where the facts live; **FLAG** = outdated, missing or inconsistent; **QUESTION** = a decision whose rationale I could not find in the repository. Delete this block and the bullets once the text is drafted.
>
> How this chapter divides the work with chapter 5: chapter 5 says *what* is computed and why (biology, thresholds, statistics); chapter 6 says *how* the software does it. Refer back to chapter 5 for parameter values rather than repeating them.

## 6.1. Requirements and Design Goals

Define what the system must do and the qualities it should have, such as reliability, usability, speed, or compatibility with existing tools.

### Draft

The requirements of the system were not fixed in full at the outset. The project extends an earlier SNP-prioritisation workflow (Pfister, 2026). That workflow was imported into the project repository at the start of the thesis and covered candidate selection, the five evidence layers and the priority score (Steps 1–6; Section 6.4). The within-domain ranking, the domain candidate panel, the trait-specific scores, the benchmarks and the follow-up analyses were added during the thesis. Several safeguards were introduced or tightened when errors were found during development (Appendix X). This section describes the requirements and quality goals of the final system, and states which mechanisms were already part of the imported workflow.

**Functional requirements.** The system must:

1. extract from the GWAS Catalog association file the associations that match the gene lists and trait keywords of the eight biological domains (Section 5.3);
2. annotate each candidate with five evidence layers, drawn from local files and two web services, and combine them into a priority score (Section 5.4);
3. rank the candidates within each domain (Step 7). The ranking is the common starting point of two separate branches:
   - a *domain candidate panel*, obtained by LD clumping the ranked candidates within each domain (Steps 8–9);
   - *trait-specific scores*, obtained by curating discovery GWAS effects for the ranked candidates, checking the eligibility of each variant, clumping again within each trait and domain, and calculating and standardising the scores in the reference sample (Steps 10–13);
4. calculate each trait-specific score with GWAS weights and with equal weights and, optionally, with biological weights. Biological weighting is switched on by a command-line option and was used in all reported analyses (Section 5.4);
5. calculate published polygenic scores in the same reference sample and measure their agreement with the trait-specific scores (Sections 5.7 and 5.8);
6. compare domain scores weighted by perceived-age effects with a score built from the genome-wide significant perceived-age leads, with and without the leads that overlap the domain SNPs (Section 5.7.1);
7. support follow-up analyses that read the stored results without changing them: confidence intervals, lead-SNP and top-k scores, regional decomposition and the biological-weight sensitivity analysis (Section 5.8).

**Quality goals.** Table 6.1 lists the qualities the system was designed to have and the main mechanisms that support them. The goals describe what the design aims for. The extent to which the current implementation achieves them is stated after the table.

*Table 6.1. Quality goals and the mechanisms that support them.*

| Goal | Meaning in this system | Mechanism |
|---|---|---|
| Reproducibility | A rerun with the same inputs, software and settings should give the same outputs, and each result can be traced to the inputs that produced it. | SHA-256 checksums of key inputs and outputs, recorded from Step 8 onwards and for the GWAS Catalog file in Step 1 (Section 6.3); a fixed bootstrap seed; Steps 10–13 and the benchmarks refuse to write into an existing output directory |
| Traceability | Candidates, variants and samples excluded by the main selection steps are recorded with a reason. | Audit tables next to the outputs, such as the panel audit and the eligibility audits; a ledger of the matched GWAS Catalog associations, with multi-SNP records in a separate table |
| Transparent settings | Thresholds, weights and file locations are defined as named, documented settings rather than as unexplained numbers in the analysis code. | Domain definitions, scoring thresholds and weights in a configuration module; trait-specific settings files; file locations, the PLINK 2 executable and the LD parameters adjustable through environment variables; further parameters as named constants in individual modules or as command-line options (Section 6.6) |
| Fail rather than guess | Inconsistent or ambiguous input is not resolved silently: it either stops the run or is excluded with a recorded reason. | Errors for missing columns, duplicate identifiers, invalid values and mismatched upstream checksums; ambiguous or unevaluable variants are left unresolved or excluded, and recorded (Section 5.3) |
| Modest hardware | The full analysis runs on a single computer without a cluster. | The GWAS Catalog is read in chunks, files are hashed in blocks, and the largest published scores are matched one chromosome at a time |
| Compatibility | Inputs are read in the formats in which they are distributed, and an established tool is used for the main genotype operations. | GWAS Catalog, GTEx and PGS Catalog files read as distributed; PLINK 2 for the LD of Step 8, genotype export, allele frequencies and score calculation. Other calculations are made in Python, such as the trait-level LD of Step 11 from exported genotype dosages (Section 6.5) |
| Considerate use of web services | Repeated runs reuse earlier responses where available and limit the load on external services. | PubMed and UniProt responses cached locally; request-rate limit for PubMed only; failed requests are not cached and are marked in the evidence tables |

Of these mechanisms, the central configuration module, the chunked reading of the GWAS Catalog, the local caching of web requests and the PubMed rate limit were already part of the imported workflow. The checksums, the audit tables and the protection against overwriting were added during the thesis. Some mechanisms were introduced together with corrections. For example, after records describing haplotypes or SNP–SNP interactions were found to be treated like single-SNP associations, they were kept in a separate table and excluded from selection (Section 5.3; Appendix X).

The goals are not guarantees. A rerun can differ from the reported results for several reasons:

- genes without a cached response are queried again, and PubMed and UniProt change over time;
- a failed request is marked but scored as absent evidence, so the run continues with a lower score for that gene;
- the raw inputs of Steps 2 to 5 have no recorded checksums;
- the Python dependencies are specified as version ranges.

No failed request occurred in the reported run. These limitations are discussed in Sections 5.9 and 6.8.

**Out of scope.** The system is a command-line research tool for a single user. It has no graphical interface and is not a web service. It does not use individual-level phenotypes, and it does not fit or train any model: all weights come from published GWAS results or from fixed rules (Chapter 5).

### Notes for 6.1 (delete before submission)

- **Revised 16 December 2026** against the code, the Git history and the revised chapter 5.
- **Please confirm:**
  - **The imported workflow is Pfister (2026).** The Git history begins on 28 Sep 2026 (commits `817de40` and `8c4e55c`) with Steps 1–6: Catalog filtering, the four evidence modules, the PubMed and UniProt clients, `final_score.py`, `config.py`, tests and CI. The new modules were added on these dates:

    | Steps | Component | Added | Commit |
    |---|---|---|---|
    | 7 | Ranking | 30 Sep | `a954ae8` |
    | 8 | LD clumping | 1 Oct | `7739b1c` |
    | 9 | Panel | 5 Oct | `cc734fd` |
    | 10 | Effect curation | 29 Nov | `9031fba` |
    | 11–12 | Eligibility and scoring | 2 Dec | `bfc8294` |
    | 13 | Standardisation | 3 Dec | `0de8698` |
    | – | Benchmarks | 3 Dec | `552817a` |
    | – | Follow-up scripts and perceived age | 7–11 Dec | – |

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

Present the main components and their relationships. Explain the overall design and major architectural decisions, supported by a diagram.

### Draft

The workflow was implemented as a Python package of 23 modules, a command-line runner and four standalone analysis scripts. PLINK 2 (Chang et al., 2015) is the only external program. Table 6.2 groups the modules by the scientific task they perform, in the order of the workflow. A full inventory with the inputs and outputs of each module is given in Appendix Z. Figure 6.1 shows how the components depend on one another.

*Table 6.2. Modules grouped by scientific task.*

| Scientific task | Steps | Modules | Role |
|---|---|---|---|
| Candidate selection | 1 | `filter_gwas_catalog` | Extracts the associations that match a domain's genes and keywords and keeps one association per SNP (Section 5.3) |
| Biological evidence | 2–5 | `skin_expression`, `eQTL_pQTL`, `literature_evidence`, `pathway_evidence`, `pubmed_client`, `uniprot_mapping` | Produce the five evidence layers: skin expression, eQTL and pQTL (both from Step 3), literature and pathways. The two clients query PubMed and UniProt (Section 5.4) |
| Prioritisation | 6–7 | `snp_priority_score`, `domain_ranking` | Combine the evidence layers into the priority score and rank the candidates within their domain |
| Domain candidate panel | 8–9 | `ld_clumping`, `final_candidate_panel` | Clump the ranked candidates in order of rank and assemble and check the panel |
| Trait-specific scores | 10–13 | `gwas_effects`, `reference_samples`, `score_eligibility`, `paired_scores`, `score_standardization`, `score_figures` | Curate the discovery GWAS effects of one trait, select the reference samples and eligible variants, calculate the score versions and standardise them |
| Benchmarking | – | `pgs001897_benchmark` | Calculates a published score in the reference sample and its agreement with the trait-specific scores (Section 5.7) |
| Perceived-age comparison | – | `perceived_age_source`, `perceived_age`, `perceived_age_comparison` | Prepare the perceived-age summary statistics, build the scores and run the comparison (Section 5.7.1) |
| Shared infrastructure | all | `config`, `utils` | Domain definitions, thresholds, weights and default paths; shared functions for reading tables, splitting gene fields and hashing files |

**Components and their relationships.** The runner, `run_pipeline.py`, calls the main function of each of Steps 1 to 13. Each of these steps can also be run directly from its own module. The modules share the configuration and helper modules. Later modules also reuse functions of earlier ones, for example the PLINK 2 call of the LD clumping module and the genotype functions of the eligibility module. Only the evidence modules of Steps 4 and 5 contact external services, through the PubMed and UniProt clients. The other evidence modules read local files.

PLINK 2 is called by the modules of Steps 8 and 11 to 13, by the benchmark module and by the perceived-age comparison. It extracts samples and variants, exports genotype dosages, estimates allele frequencies, computes the LD of Step 8 and sums weighted dosages into scores. The decisions specific to this study are implemented in Python. These include the clumping in order of biological rank and the trait-level LD of Step 11, which is computed from the genotype dosages exported by PLINK 2 (Section 6.4).

The main pipeline and the follow-up analyses are separate:

- The *main pipeline* consists of Steps 1 to 13 and is run through the runner. The runner can also run the benchmark of one of the two pigmentation scores directly after Step 13.
- The *benchmark module* and the *perceived-age comparison* have their own command-line entry points. The perceived-age comparison reuses the functions of Steps 10 to 13 to build its scores.
- The *analysis scripts* calculate the confidence intervals and summary figures, the lead-SNP and top-k comparison, the regional decomposition and the biological-weight sensitivity analysis (Sections 5.5 and 5.8). They read the stored results and write to their own folders. Two of them rerun parts of the pipeline in temporary folders: the regional decomposition reruns the benchmark on a subset of the published variants, and the sensitivity analysis reruns Step 12 with other increments.

*Figure 6.1 (to draw)*

*Figure 6.1. Software architecture. The runner calls the modules of Steps 1 to 13, which share the configuration and helper modules. The evidence modules read local databases, and the modules of Steps 4 and 5 query PubMed and UniProt through two clients with local caches. The modules of Steps 8 and 11 to 13, the benchmark module and the perceived-age comparison call PLINK 2. The benchmark module, the perceived-age modules and the analysis scripts read the stored results, reuse pipeline functions where needed, and write to separate folders. Figure 5.1 shows the corresponding flow of data and analyses.*

**Structure of the workflow.** The steps do not form a single chain. Steps 2 to 5 each read the Step 1 candidates independently and together produce five evidence layers, because Step 3 provides both the eQTL and the pQTL layer. Step 6 combines their outputs. The full Step 7 ranking is the common starting point of two separate branches (Section 5.1):

- Steps 8 and 9 build the domain candidate panel.
- Steps 10 to 13 build the trait-specific scores from the full ranking, so the scores are not restricted to the SNPs of the panel (Section 5.3).

The runner runs Steps 1 to 9 by default. Options select the first and last step, so a subset of steps can be run or rerun. Starting from an intermediate step requires the outputs of the earlier steps to exist. Steps 1 to 9 read them from the results folder, and Steps 11 to 13 read the checkpoint directories that are passed to them as options. Biological weighting is optional and is switched on in Step 12 by a command-line option.

In the reported analyses, Steps 10 to 13 were run separately for each of the nine benchmark traits, each with a settings file that names the trait's discovery GWAS. For seven traits, one run of Step 12 produced all three weighting methods. For skin colour and tanning, Steps 12 and 13 were run a second time, in a separate folder, to add the biologically weighted scores. The perceived-age comparison ran Steps 10 to 13 for two candidate sets, the Step 7 ranking and the Step 9 panel.

**Architectural decisions.** A plain Python runner was sufficient because the main analysis follows a defined sequence of steps and individual steps can be rerun with command-line options. The dependencies between the steps are few and fixed, and the full analysis ran on a single computer. A workflow manager such as Snakemake or Nextflow was therefore not used.

The steps exchange their results as files. Steps 1 to 9 write tables, reports and audits to the results folder, and Steps 10 to 13 write to new checkpoint directories (Section 6.3). This makes every intermediate result available for inspection and for comparison between runs, and allows a single step to be rerun without repeating the earlier ones. Each step is a separate module with its own entry point, so it can be tested and run on its own (Section 6.7).

The domain candidate panel and the trait-specific scores were built in two phases. Steps 1 to 9 need no trait information and run by default. Steps 10 to 13 are run on request for each trait. A trait can therefore be added without rerunning the prioritisation, and each trait's checkpoints record the ranking they were built from (Section 6.3).

PLINK 2, an established and widely used program, was used for the main genotype operations rather than reimplementing them. The calculations specific to this study were written in Python on top of its output (Section 6.5).

The follow-up analyses are kept apart from the main pipeline. They read the finished results and write to their own folders or to temporary folders, so they are not intended to modify the results of the pipeline.

The settings of the workflow are described in Section 6.6, the software versions and reproducibility limitations in Section 6.8, and the version of the code used for the thesis in Section 5.9.1.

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
  - **Figure 6.1** is deferred. The caption was revised, and the figure should complement Figure 5.1: software components and dependencies here, data and analysis flow there.
- **Out of date in the code (not changed):**
  - The Step 13 label in `STEPS` still says "and generate thesis figures"; those come from `scripts/thesis_figures.py`.
  - The `--domains` help text says "all longevity domains".
  - The old "(2.1) … (2.5)" step labels and the "longevity" wording in the docstring have already been fixed.

## 6.3. Data Flow and Processing Pipeline

Trace data through the system, showing inputs, processing stages, intermediate outputs, and final results. Identify important formats and interfaces.

### Draft

Most data pass between the steps as tab-separated tables. Table 6.3 lists, for each step, its main inputs, its main outputs and the content it adds. The steps do not simply read the output of the step before them (Section 6.2). Steps 2 to 5 each read the Step 1 candidates. The full Step 7 ranking is the starting point both of the domain candidate panel (Steps 8–9) and of the trait-specific scores (Steps 10–13). Figure 5.1 shows the same flow from the side of the analysis.

*Table 6.3. Main inputs, outputs and added content of each step. The outputs of Steps 1 to 9 are in `results/`; those of Steps 10 to 13 are in a run directory under `results/scores/`.*

| Step and module | Main inputs | Main outputs | Added content |
|---|---|---|---|
| 1 `filter_gwas_catalog` | GWAS Catalog association file | `01_filtered_gwas_snps.tsv` (one row per SNP); ledger of matched associations; table of multi-SNP records | `SNP`, `GENE(S)`, domain tags, `PRIMARY_DOMAIN`, trait, p-value, position, risk allele, study, match reason |
| 2 `skin_expression` | Step 1 genes; HPA tissue table | `02_skin_expression_scores.tsv` (one row per gene with a skin record) | nTPM, `SKIN_EXPRESSION_SCORE` |
| 3 `eQTL_pQTL` | Step 1 table; GTEx v10 pairs; deCODE files | `03_eqtl_pqtl_evidence.tsv` (one row per SNP) | `EQTL_SCORE`, `PQTL_SCORE`, matched tissues or proteins, minimum p-values, source status |
| 4 `literature_evidence` | Step 1 genes; PubMed | `04_literature_evidence.tsv` (one row per gene) | Hit count, `LITERATURE_SCORE`, lookup status |
| 5 `pathway_evidence` | Step 1 genes; UniProt; Reactome file | `05_pathway_evidence.tsv` (one row per gene and domain) | UniProt accession, matched pathways, `PATHWAY_SCORE`, lookup status |
| 6 `snp_priority_score` | Tables of Steps 2–5 | `06_snp_priority_score.tsv` | Gene-level scores per SNP, `SNP_PRIORITY_SCORE`, global rank, `PRIORITY`, main reason |
| 7 `domain_ranking` | Step 6 table | `07_domain_normalized_ranked_snps.tsv` | `DOMAIN_RANK`, `DOMAIN_PERCENTILE`, `DOMAIN_SIZE` |
| 8 `ld_clumping` | Step 7 table; reference panel | `08_domain_ld_clumped_snps.tsv`; manifest; report; reference-matching audit | Reference match, `LD_STATUS`, index SNP, r², distance |
| 9 `final_candidate_panel` | Step 8 table and manifest | `09_final_candidate_panel.tsv` (panel only); audit of all candidates; report | Panel status and reason, final rank and domain size |
| 10 `gwas_effects` | Step 7 table; Step 1 table and ledger; GWAS Catalog; trait settings; effect extract | `10_effects/`: verified effects, coverage and lineage audits, manifest | Effect and other allele, signed effect, position, discovery p-value, source and verification evidence |
| 11 `score_eligibility`, `reference_samples` | Step 10 checkpoint(s); Step 7 table; reference panel; eligibility settings | `11_eligibility/`: eligible variants per model, sample lists, reference frequencies, audits, manifest | Counted allele, GWAS and equal weights, harmonisation, effect-allele frequency in the reference |
| 12 `paired_scores` | Step 11 checkpoint; with biological weighting also the Step 7 and Step 2 tables | `12_raw_scores/`: raw scores per individual, model summary, manifest | Raw GWAS-weighted and equal-weighted scores, biologically weighted score if requested, observed and imputed loci, coverage status |
| 13 `score_standardization`, `score_figures` | Step 11 and Step 12 checkpoints | `13_standardized/`: standardised scores, summary per model (`sensitivity.tsv`), locus contributions, SNP counts, figures, manifest | z-scores; difference, ranks and rank change between GWAS-weighted and equal-weighted scores; biologically weighted z-score and its rank correlation with the GWAS-weighted score, if present |

**Input formats.** The sources and versions of the input data are given in Table 5.1; only their formats are described here.

- *Tab-separated text:* the GWAS Catalog association file, the HPA tissue table, the Reactome mapping file and the deCODE pQTL files. The deCODE files are compressed and hold one protein each.
- *Parquet:* the GTEx v10 significant pairs, which pandas reads through the `pyarrow` library (Section 6.5).
- *Web services:* PubMed and UniProt, queried through NCBI E-utilities and the UniProt REST interface.
- *Genotypes and scores:* the reference genotypes are a PLINK 2 fileset (`.pgen`, `.pvar`, `.psam`), and the published scores are the harmonised GRCh38 scoring files of the PGS Catalog.
- *Coordinate mapping:* the UCSC chain file used for the build conversions described in Section 5.3.
- *Prepared by hand for each trait:* a JSON settings file that identifies the discovery GWAS and records how its effects were verified, and a tab-separated extract of its effects (Section 5.2).

How a table is read depends on its content. The GWAS Catalog file and the variant-level candidate tables passed between Steps 1 and 9 are read with every column as text, and each step converts only the values it uses into numbers. This preserves identifiers, alleles and p-values written in scientific notation exactly as they appear in the source. Other inputs are read with numerical types where the step needs them: the expression values of the HPA table and the p-values of the GTEx pairs are read as numbers. In Step 6, the gene-level tables of Steps 2, 4 and 5 are read with automatic type inference. The values that later steps derive from the source data, such as scores, weights and harmonised alleles, are new columns. They do not replace the source values.

**Interfaces between steps.** Three kinds of table are linked:

- *variant-level tables* (Steps 1, 3 and 6 to 9), keyed by the rsID in the `SNP` column;
- *gene-level tables* (Steps 2 and 4), keyed by the gene symbol;
- *the gene–domain table* (Step 5), keyed by gene symbol and primary domain.

Step 6 attaches the gene-level scores to each SNP through the genes named in its `GENE(S)` field. Where several genes are named, it takes the highest score among them, and the pathway score is looked up within the SNP's primary domain (Section 5.4).

The steps differ in whether they keep all candidates:

- Steps 3 and 6 to 8 keep every candidate and add columns to the table of the step before. The Step 8 table therefore holds the complete record of how each candidate was scored, ranked and clumped.
- Step 9 writes the selected candidates to the panel and all candidates, with the panel decision, to its audit.
- Steps 10 and 11 select variants: Step 10 those with a verified effect in the discovery GWAS, and Step 11 those that pass the eligibility checks and the trait-level clumping. Their audits record the reasons for the variants that were not selected (Section 5.3).
- From Step 12 on, the tables hold one row per individual and model.

**Checkpoints.** Steps 10 to 13 hand over whole directories, called checkpoints, rather than single files, because each step produces several related files. The runner passes each checkpoint to the next step, and a step can also be started from an existing checkpoint by naming it on the command line.

Each of these steps, and the benchmark module, builds its output in a temporary directory next to the final location. It gives the directory its final name only after all files and the manifest have been written, and it refuses to write into a directory that already exists. A published checkpoint is therefore never overwritten, and a step that stops with an error normally leaves no partial checkpoint. A checkpoint can be complete but record that no model could be scored, for example when no variant was eligible; its manifest then states this status. Step 12 is an exception to the rule that failures leave nothing behind. If scoring fails, it publishes a diagnostic directory under the requested name, containing the PLINK 2 logs and a manifest with the status `scoring_failed` and the error message. Such a directory is not a valid checkpoint, and Step 13 does not accept it.

Steps 1 to 9 write into the results folder and replace the files of an earlier run. Step 8 writes its table and manifest to temporary files first and replaces the old files only when both are complete. It keeps the working files of a failed run for diagnosis in an intermediate folder.

**Manifests and checksums.** A manifest is a JSON file written alongside the output of a step. It records the parameters, the PLINK 2 version and commands where PLINK 2 is used, and SHA-256 checksums of selected inputs and outputs. A checksum identifies the exact content of a file (Section 5.9). Two uses are distinguished below. Some checksums are only *recorded*, for later comparison. Others are *verified*: the step recomputes the checksum before using the file and stops if it differs.

- *Step 1* records the checksum of the GWAS Catalog file in every row of its association ledger.
- *Step 8* records the checksums of its Step 7 input, its output table and the reference genotype files.
- *Step 9* writes no manifest. It verifies that the Step 8 table matches the checksum in the Step 8 manifest and records that checksum in its report.
- *Step 10* verifies the effect extract against the checksum in the trait settings. It records the checksums of the Step 7 table, the association ledger, the GWAS Catalog file and the settings, but not of its own outputs.
- *Step 11* verifies that the Step 10 checkpoint was built from the same Step 7 table. It records the checksums of the Step 10 files it reads and of all its own outputs.
- *Step 12* verifies every Step 11 file it reads against the Step 11 manifest. With biological weighting, it also verifies that the Step 7 table matches the checksum recorded by Step 11. The Step 2 table is recorded but not verified.
- *Step 13* verifies that the Step 12 checkpoint was built from the same Step 11 checkpoint and checks the files it reads against their manifests.

Steps 11 to 13 and the benchmark module also check that the reference genotype files did not change while they were running. The benchmark module verifies that it uses the same reference genotypes as Step 11. It records the checksum of the published scoring file and of the Step 13 manifest.

The follow-up analyses write their own manifests with their parameters and the checksums of their inputs and outputs. Where a bootstrap is used, the manifest also records the random seed. The manifests of the analysis scripts record the versions of the main Python packages, and some also record the PLINK 2 version. The raw inputs of Steps 2 to 5 have no recorded checksums. The checksums show that a file is the one recorded. They do not show that the analysis would give the same result in another software environment (Section 6.8).

**Local cache.** The PubMed and UniProt clients store their responses as JSON files in a local cache directory:

- *PubMed:* the hit count and the identifiers of the top publications, keyed by gene and by the query vocabulary, so that a change to the search terms leads to new queries.
- *UniProt:* the reviewed accession for each gene, or the confirmed absence of one.

A repeated run reads stored responses instead of querying the services again. Genes without a stored response are queried, and failed requests are not stored, so a repeated run can still depend on the services and can return different evidence if the online databases have changed. The `--no-cache` option of the runner neither reads nor writes the cache, so every gene is queried again (Section 6.6).

**Outputs.** Steps 1 to 9 write to the results folder, and their numbered file names (`01_` to `09_`) follow the order of the steps.

- *Trait runs:* each trait has its own run directory under `results/scores/`, with one subfolder for each of Steps 10 to 13 and one for each benchmark. For skin colour and tanning, a further `biological/` subfolder holds the second runs of Steps 12 and 13 that added the biologically weighted scores (Section 6.2).
- *Perceived age:* the comparison has its own directory, with a subfolder for each of its two candidate sets.
- *Follow-up analyses:* the benchmark summary with its confidence intervals and figures, the top-k comparison, the regional decomposition (at both window sizes) and the sensitivity analysis are written to separate folders.

The stored results, the large intermediate files and the raw inputs are treated differently. The reported results are kept under version control (Section 5.9.1). Large intermediate files are excluded: the PLINK 2 working files of Step 8 and the compressed variant audits of most benchmarks. The uncompressed audits of the two pigmentation benchmarks and of the perceived-age comparison are tracked. The raw inputs are obtained from their sources and are not part of the repository (Section 5.9.1).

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

Explain the internal logic of your main components and any new algorithms. Use pseudocode, equations, or diagrams where they clarify your contribution.

### Draft

This section describes the internal logic of the main components. Parameter values and their justification are given in Chapter 5, the technologies in Section 6.5 and the tests in Section 6.7. Three components are given as pseudocode: candidate selection from the GWAS Catalog (Algorithm 6.1), biology-first LD clumping (Algorithm 6.2) and paired scoring of the three weighting methods (Algorithm 6.3). The remaining components apply established procedures or simple rules and are described in prose.

**Origin of the components.** The workflow extends an earlier SNP-prioritisation workflow (Pfister, 2026), which was imported into the project repository at the start of the thesis. Table 6.4 shows which components were adapted from it and which were developed for this thesis.

*Table 6.4. Components adapted from the earlier workflow and components developed for this thesis.*

| Component                                                                    | Steps  | Origin  | Changes made for this thesis                                                                                                                                                                                                               |
| ---------------------------------------------------------------------------- | ------ | ------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Domain definitions, gene-and-trait matching, chunked reading of the Catalog, deduplication by lowest p-value, primary domain and domain tags | 1      | Adapted | Keywords matched as whole words or phrases instead of as substrings; multi-SNP records excluded from selection and kept in a separate table; every matched association recorded in a ledger with an identifier derived from the Catalog checksum, the record number and the record content; the run stops if the Catalog changes while it is read |
| Evidence layers                                                              | 2–5   | Adapted | Reactome pathways defined per domain; eQTLs taken from all significant GTEx variant–gene pairs instead of lead variants; pQTL support restricted to genome-wide significance; 33 instead of 11 deCODE protein files                       |
| Priority score, global rank and priority classes                             | 6      | Adapted | Weights, global rank and priority classes unchanged; pathway score looked up for the primary domain of the SNP                                                                                                                             |
| Within-domain ranking                                                        | 7      | New     | –                                                                                                                                                                                                                                         |
| Biology-first LD clumping                                                    | 8      | New     | –                                                                                                                                                                                                                                         |
| Panel assembly and consistency checks                                        | 9      | New     | –                                                                                                                                                                                                                                         |
| Effect curation, eligibility, paired scoring, standardisation                | 10–13 | New     | –                                                                                                                                                                                                                                         |
| Benchmarking, perceived-age comparison, analysis scripts                     | –     | New     | –                                                                                                                                                                                                                                         |

The corrections to Steps 1, 3 and 5, and their effect on the results, are listed in Appendix X.

Table 6.4 records where the code originated; it does not by itself indicate which parts are new as methods. Three kinds of contribution can be distinguished:

- *Methodological:* the within-domain ranking (Step 7), its use as the selection order in LD clumping (Steps 8 and 11), and the paired comparison of GWAS-weighted, equal-weighted and biologically weighted scores computed from identical variants, samples and dosages (Steps 12 and 13). The individual operations, such as greedy clumping and weighted dosage sums, are standard; what is specific to this workflow is the order in which candidates are considered and the way the scores are paired.
- *Software:* the association and multi-SNP ledgers, the checkpoints, manifests and audit tables, and the benchmark registry. They make the workflow traceable and stop it on inconsistent inputs, but they do not change the method.
- *Established:* gene-and-trait matching and deduplication (inherited from the earlier workflow), allele harmonisation, call-rate filters, PLINK 2 scoring, standardisation and the confidence intervals, which follow standard practice and are implemented rather than proposed here.

**Candidate selection (Step 1).** Algorithm 6.1 shows how candidates are extracted from the GWAS Catalog and assigned to domains. The selection criteria are given in Section 5.3.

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

Reading in chunks means that the Catalog file is never held in memory as a whole. The matched associations are kept in memory, so memory use grows with the number of matches rather than with the size of the file. Records without an rsID enter the ledger but contribute no candidate. The candidate table has one row per SNP, and Steps 3, 6 and 7 keep this unit. Steps 2 and 4, by contrast, produce gene-level tables and Step 5 a table per gene and domain, which Step 6 joins back to the SNPs (Section 6.3). All later domain-specific operations use the primary domain; the domain tags are kept as an annotation. In the reported run, each of the 409 matched associations matched a single domain, so no SNP carried more than one domain tag and the domain order in line 14 did not affect any assignment.

**Priority score and within-domain ranking (Steps 6 and 7).** Step 6 combines the five evidence scores with the weights of Section 5.4. The eQTL and pQTL scores are taken per SNP from Step 3. The pathway, skin-expression and literature scores are gene-level: for each SNP, the highest score among the genes in its gene field is used, and the pathway score is looked up for the SNP's primary domain. Step 6 also sorts all candidates by score, with ties ordered by rsID, numbers them consecutively as a global rank and assigns the descriptive priority classes of Section 5.4. Step 7 adds, within each primary domain, the competition rank, the percentile and the domain size defined in Section 5.4. Neither step removes a candidate. The global rank and the priority classes are descriptive and are not used by any later step. The within-domain rank sets the order of LD clumping in Steps 8 and 11 and the order of the panel in Step 9.

**Biology-first LD clumping (Step 8).** Standard clumping, as implemented in PLINK's `--clump` (Chang et al., 2015), considers variants in order of their association p-value, subject to p-value thresholds, and keeps the most significant variant of each correlated group. In Step 8 the order is set by the within-domain rank instead, and the GWAS Catalog p-value only breaks ties. PLINK 2 computes the allele counts and the pairwise r²; the selection is implemented in Python (Algorithm 6.2).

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

Algorithm 6.2 differs from standard clumping in four respects. The selection order is biological, and no p-value threshold is applied. Candidates are compared only within their domain, so that each domain panel is complete in itself. A missing r² stops the run instead of being read as independence. Candidates whose LD cannot be evaluated receive their own status instead of being dropped silently. As in PLINK's default clumping, a clumped SNP never becomes the index of another. The retained SNP of each correlated group is the highest-ranked evaluable candidate that is not already clumped. A better-supported SNP at the same locus is therefore not represented if it has no unique reference record or its LD cannot be evaluated.

**Panel assembly (Step 9).** Step 9 checks that the Step 8 table matches the checksum in the Step 8 manifest and that it is internally consistent before writing anything. Every status must be known, and every retained SNP must name itself as index. An r² and a distance must be recorded for clumped SNPs only, and must lie within the threshold and window recorded in the manifest. Every clumped SNP must name a retained index SNP of the same domain that precedes it in the order of Algorithm 6.2. Any violation stops the run. The retained SNPs form the panel and are numbered consecutively within each domain. Every candidate remains in the audit with its status and reason.

**Effect curation and eligibility (Steps 10 and 11).** Step 10 curates effects and Step 11 decides eligibility. Step 10 looks up every candidate of the full Step 7 ranking by rsID in one chosen discovery GWAS, whose file must match the checksum recorded in its settings. It records the effect allele, the other allele and the signed effect, with odds ratios converted to log odds. It excludes records with invalid coordinates, alleles or effects, and uses no effect for a SNP whose records give conflicting effects. Every candidate appears in the effect audit with its outcome. Step 11 applies the eligibility criteria of Section 5.3 to the curated effects and follows established practice for polygenic scores (Choi et al., 2020; Marees et al., 2018). Its matching starts from the rsID, not from the position. The rsID must identify a single reference-panel record, whose GRCh38 position must equal the expected position and whose two alleles must match the effect and other alleles directly or on the opposite strand. A variant from a source on another build, or a palindromic variant, is accepted only with an entry in a harmonisation-evidence file, and such a variant must then match the panel's alleles directly. The call rates are computed from genotype dosages exported once by PLINK 2.

The eligible variants are then clumped again, separately for each trait and domain (Section 5.3). This second clumping follows the greedy rule of lines 10–17 of Algorithm 6.2, with four differences:

- *r²:* computed in Python as the squared correlation of the exported dosages in the reference samples, using the individuals observed for both variants, instead of by PLINK 2.
- *Tie-breaks:* after the within-domain rank, the discovery p-value (missing or unusable values last) and then the GRCh38 variant key, instead of the GWAS Catalog p-value and the rsID.
- *Missing r²:* a variant whose r² with a retained variant in the window cannot be calculated, and which is not clumped by another retained variant, is excluded as unevaluable; the run does not stop.
- *Scope:* only variants that passed the eligibility checks take part, and the r² between retained variants of different domains of the same trait is recorded but not used for exclusion.

**Paired scoring (Step 12).** The comparison of the three weighting methods relies on scores that differ only in their weights. For individual $i$ and weighting method $m$, the raw score of a model, that is, of one trait and one domain, is

$$
S_i^{(m)} = \sum_{j=1}^{J} w_j^{(m)} G_{ij} ,
$$

where $J$ is the number of eligible variants of the model, $G_{ij}$ the dosage of the counted allele of variant $j$, that is, the effect allele aligned to the reference panel, and $w_j^{(m)}$ the GWAS-weighted, equal-weighted or biologically weighted weight of Section 5.4. A missing dosage is replaced by $2\hat{p}_j$, where $\hat{p}_j$ is the frequency of the counted allele in the reference sample, as frozen by Step 11.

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

The equal and GWAS weights are fixed by Step 11; only the biological weights are computed in Step 12. The Step 2 table is used to check the skin-expression scores of the Step 7 table and to distinguish evidence that is absent from evidence that is unavailable; only a score above 0 counts towards $k_j$. Because the scores of a model share every input except the weights, their differences can be attributed to the weighting alone. For skin colour and tanning, the biologically weighted scores come from a second run of Steps 12 and 13 on the same Step 11 checkpoint (Section 6.2).

Step 13 standardises every score in the reference sample (Section 5.3) and checks each raw score against a recomputation from the exported dosages. For the GWAS-weighted and equal-weighted scores only, it computes the difference of the standardised scores, the change in each individual's rank and the contribution of each variant to the difference. The biologically weighted score is standardised but not included in these differences; it is compared with the published scores in the benchmark stage.

**Benchmark matching.** The benchmark module computes each published score in the same samples with PLINK 2. Its matching rules are given in Section 5.3. A registry in the module records, for each published score:

- the trait and the domain or domains it is compared with;
- the direction of the study score and of the published score;
- the weight type declared in the PGS Catalog;
- whether the score is matched by position and allele pair instead of by rsID;
- whether the published score itself is reversed.

The header of the scoring file must agree with this entry, giving the PGS identifier, GRCh38 harmonised positions and the declared weight type, and the declared number of variants must equal the number of rows. The three scores matched by position and allele pair (actinic keratosis, aspartate aminotransferase and hand grip strength) are also processed one chromosome at a time. The scoring file and the reference variant file are split by chromosome, each chromosome is matched and scored separately, and the partial sums are added for each individual. Only one chromosome's matching is therefore held in memory at a time. The orientation of the domain score and the published score is then aligned from the registered directions (Section 5.3).

**Confidence intervals.** The interval methods are described in Section 5.8. The primary interval for each ρ uses the Fisher z transformation with the variance of Bonett and Wright (2000). The paired percentile bootstrap gives an additional interval for ρ and the interval for Δρ. In the implementation, a comparison consists of one published score and all domain scores compared with it, and in each replicate all of these scores are evaluated on the same resampled individuals. A new random-number generator is created for every comparison from the same fixed seed. The intervals of a comparison therefore do not depend on the order in which comparisons are processed or on which other comparisons are run, and an automated test checks this property. This order independence is not statistical independence: all comparisons use the same individuals and the same resampling sequence.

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

Describe the programming languages, libraries, frameworks, and storage solutions used. Explain choices that materially affect the system.

### Draft

The workflow is written in Python, and the package metadata requires Python 3.10 or later. The documented environment for the reported analyses used Python 3.13.7 (Section 5.9). No manifest records the Python version, however, and two analysis scripts recorded library versions that differ from this environment (see *Dependency versions* below). The automated tests run on Python 3.10, 3.11 and 3.12 (Section 6.7). Table 6.5 lists the libraries and external tools, the versions the package permits and the versions recorded for the reported analyses.

*Table 6.5. Libraries and external tools.*

| Component  | Type                  | Permitted versions                      | Recorded in the reported analyses                 | Use                                                                                                                                              |
| ---------- | --------------------- | --------------------------------------- | ------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------ |
| pandas     | Runtime library       | ≥ 2.0, < 3.0                           | 2.3.3 or 2.2.3 (analysis scripts only)            | Table operations in Steps 1–9 and 13 and in the analysis scripts                                                                                 |
| NumPy      | Runtime library       | ≥ 1.23, < 3.0                          | 2.5.5 or 2.0.2 (analysis scripts only)            | Array operations in the perceived-age comparison; rank correlations and bootstrap resampling in the analysis scripts                              |
| pyarrow    | Runtime library       | ≥ 14.0, no upper bound                 | Not recorded                                      | Reading the GTEx v10 Parquet files through pandas (Step 3)                                                                                        |
| requests   | Runtime library       | ≥ 2.31, < 3.0                          | Not recorded                                      | Queries to NCBI E-utilities (PubMed) and the UniProt REST interface (Steps 4 and 5)                                                               |
| matplotlib | Runtime library       | ≥ 3.6, < 4.0                           | 3.11.2 or 3.10.0 (analysis scripts only)          | Figures of Step 13 and the analysis scripts                                                                                                       |
| pytest     | Development tool      | ≥ 8.0, < 9.0                           | –                                                 | Automated tests                                                                                                                                  |
| ruff       | Development tool      | ≥ 0.6, < 1.0                           | –                                                 | Code style checks                                                                                                                                |
| PLINK 2    | External program      | Not fixed; required options are checked | v2.0.0-a.7.10 (29 Sep 2026), M1 build             | Variant and sample extraction, allele counts and frequencies, Step 8 LD, dosage export and weighted dosage sums (Chang et al., 2015)              |

The runtime libraries are installed with the package; the development tools are listed in a separate requirements file. Steps 10–12, the benchmark and the perceived-age modules read and write their tables with Python's standard `csv` module rather than with pandas. PLINK 2 is an external program and is not installed with the package. It is found on the system path or through an environment variable (Section 6.6), and its version is recorded in the manifests of the steps that call it (Section 6.3). The exact version is not enforced. Steps 8 and 12 and the benchmark check that the installed program supports the options they use, and Step 11 checks that it reports itself as PLINK 2.

**Choice of tools.** The workflow combines a general-purpose language and table library with an established command-line genetics program. The data analysed in detail are small: 267 candidate SNPs, at most 40 eligible variants per score and 525 reference samples. The external inputs from which they are drawn are large, however. They include:

- the GWAS Catalog association file (about 0.6 GB);
- the 33 compressed deCODE files (about 29 GB in total);
- the genome-wide reference panel;
- published scoring files with up to 6.8 million variants.

These inputs are processed on a single computer, without a database or a cluster, by reading only what each step needs:

- The GWAS Catalog is read in chunks of 200,000 rows and the deCODE files in chunks of 2,000,000 rows, and only matching rows are kept.
- Only the required columns are loaded from the GTEx, deCODE, HPA and Reactome files.
- The reference variant file and the published scoring files are read line by line. The three published scores matched by position are processed one chromosome at a time (Section 6.4).
- The binary genotype file is read only by PLINK 2, which extracts the required variants and samples before any further computation.

PLINK 2 was used for the genotype operations because it reads the binary genotype format directly and is widely used for LD estimation and polygenic scoring (Chang et al., 2015). Frameworks such as Hail, scikit-allel or the R package bigsnpr provide comparable genotype operations. They were not evaluated for this workflow, and Hail and bigsnpr would add a further runtime environment (Spark or R). Two libraries serve a single task each: pyarrow is needed only because GTEx distributes its v10 significant pairs as Parquet, and requests only for the two web services.

**Division of work between PLINK 2 and Python.** PLINK 2 performs the operations on the binary genotype files:

- extracting variants and samples;
- counting alleles in Step 8 and estimating allele frequencies for the published scores;
- computing the Step 8 r²;
- exporting genotype dosages;
- computing the weighted dosage sums of Step 12 and of the benchmark.

Python implements the rest:

- candidate selection, the evidence layers and the prioritisation;
- the clumping decisions, allele harmonisation and call-rate filters;
- the reference allele frequencies of Step 11;
- the r² of the trait-level clumping in Step 11 and of the perceived-age comparison;
- the perceived-age score;
- standardisation and the recomputation that checks the Step 12 scores;
- all statistical comparisons.

Step 11, Step 13 and the perceived-age comparison all calculate from dosages exported by PLINK 2. The differences between the two clumping procedures are described in Section 6.4.

**Dependency versions.** The package metadata and the requirements file give the same version requirements (Table 6.5). Each requirement has a lower bound, and all except pyarrow also exclude the next major version. The lower bounds have not been tested as such, because the automated tests install the newest permitted versions (Section 6.7). No lock file of exact versions was kept, so the installed versions are known only where a manifest records them:

- The manifests of Steps 1–13 and of the benchmarks record the PLINK 2 version, but no library versions.
- The biological sensitivity analysis and the script that computes the main confidence intervals and figures recorded pandas 2.3.3, NumPy 2.5.5 and matplotlib 3.11.2, the versions of the documented environment.
- The scoring comparison and the regional decomposition recorded pandas 2.2.3 and NumPy 2.0.2, and the scoring comparison also matplotlib 3.10.0.

The reported analyses were therefore not all run with the same library versions. The consequences for repeating the analyses are discussed in Section 6.8.

**Storage.** All data are stored as files; no database is used. Results and audit tables are tab-separated text, some of them compressed with gzip, and settings and manifests are JSON files. These can be inspected with a text editor, or after decompression with a spreadsheet program, compared between runs and kept under version control (Section 6.3). Some inputs are binary: the GTEx Parquet files require pandas with pyarrow, and the PLINK 2 genotype filesets require PLINK 2. File-based storage suits a workflow that runs as a fixed sequence of steps on one computer: each step reads the files of earlier steps and writes new ones, so every intermediate result remains available for inspection and can be checked against its recorded checksum. The raw inputs are not part of the repository (Section 5.9.1).

**Further implementation choices.** Three lower-level choices affect the values used in the analysis, the order of candidates and the memory needed for checksums:

- *Text-preserving table reading.* Where identifiers, alleles or p-values matter, tables are read as text. The GWAS Catalog and the candidate tables of Steps 1–9 are read with every column as text and without treating strings such as "NA" as missing. The `csv`-based modules keep all values as text by design. Numerical inputs, such as HPA expression values and deCODE p-values, are read as numbers (Section 6.3). This keeps identifiers and allele codes unchanged and leaves p-values unrounded until they are compared.
- *Decimal comparison of p-values.* A standard double-precision number holds positive values down to about 2.2 × 10⁻³⁰⁸ at full precision and down to about 4.9 × 10⁻³²⁴ with reduced precision; smaller values become zero. GWAS Catalog p-values can be smaller still: in the reported run, 6 of the 267 candidates had p-values that would have become zero, the smallest being 2 × 10⁻⁹⁴⁶, so they would have tied. Where p-values decide an order, they are therefore parsed as exact decimal numbers. This applies to the deduplication of Step 1, the clumping order of Step 8 (reused in Step 9) and the clumping order of Step 11 (reused in the perceived-age comparison).
- *Hashing in blocks.* Large files, such as the GWAS Catalog, the effect sources and the reference genotypes, are hashed in blocks of 8 MiB, so that they need not be held in memory. The block size does not affect the resulting checksum.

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

Explain how a user runs and configures the system, whether through a command line, configuration file, notebook, or graphical interface.

### Draft

The system is operated from the command line; it has no graphical interface and no notebooks. Users run the main workflow through the runner and run the benchmarks, the perceived-age comparison and the follow-up analyses as separate commands. Settings are taken from five sources: the central configuration module, constants in individual modules, environment variables, per-trait settings files and command-line options (Table 6.6). The README gives the complete commands; this section describes how the interface is organised.

**Running the workflow.** The runner, `run_pipeline.py`, executes a contiguous range of steps. Without options it runs Steps 1 to 9 for all eight domains. Its general options are:

- `--start-from` and `--stop-after`, which select the first and last step to run (1 to 13);
- `--domains`, which restricts Step 1 to some of the eight domains;
- `--no-cache`, which neither reads nor writes the local cache, so that PubMed and UniProt are queried anew.

A run that starts at a later step uses the outputs that earlier runs left in the results folder; for example, Step 6 reads the tables of Steps 2 to 5, and Step 9 also needs the Step 8 manifest. Steps 1 to 9 have no output options: their file locations follow the configuration module or environment variables.

**Trait-specific scores.** Steps 10 to 13 are run for one trait at a time and require a new output directory for each step (`--effects-output`, `--eligibility-output`, `--scores-output`, `--standardization-output`). Two settings files are passed on the command line:

- `--score-config` names the study settings of Step 10, which identify the discovery GWAS and its effect file. Without it, Step 10 produces only a coverage audit of the GWAS Catalog, and the run cannot continue to Step 11.
- `--eligibility-config` optionally names the settings of Step 11, such as the reference panel and the harmonisation evidence; omitted values take their defaults.

A run can also start from existing checkpoints instead of earlier steps: `--effects-input` for Step 11 (repeatable, so that one Step 11 checkpoint can cover several traits), `--eligibility-input` for Step 12 and `--scores-input` for Step 13. A scoring step can thus be repeated without repeating the steps before it (Section 6.3).

Biological weighting is optional and is enabled with `--biological-evidence`, which takes two paths: the Step 7 ranked candidate table and the Step 2 skin-expression table. Without it, Step 12 computes the GWAS-weighted and equal-weighted scores; with it, Step 12 adds the biologically weighted score, so that the three weighting methods of Section 5.4 are computed from the same inputs (Section 6.4). The option is accepted only when Step 12 is part of the run. For seven traits, the reported scores came from a single run with this option. For skin colour and tanning, Steps 12 and 13 were run a second time with the option, starting from the existing Step 11 checkpoint (Section 6.2).

The following command illustrates a complete run for skin colour, with biological weighting and the benchmark against PGS001897. It extends the example in the README by the biological-weighting option. It is not the historical command of the reported results, which were produced in separate runs and are documented by the manifests in their run directories (Section 6.3).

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

The command writes one directory per step under the run directory and a benchmark directory, `pgs001897`, which compares the three domain scores with the published score.

**Benchmarks and follow-up analyses.** The published scores can be computed in two ways. The runner options `--pgs001897-output` and `--pgs001937-output` run the benchmark for one of the two pigmentation scores directly after Step 13, as in the example; they are a shortcut for these two cases. The benchmark module is the general interface for all nine supported published scores. It is called with an existing Step 13 checkpoint (`--standardized-input`), a new output directory (`--output`) and the identifier of the published score (`--score-id`). By default it reads the scoring file from the folder of published scores; `--score-file` names another copy of the same scoring file. Only the nine scores registered in the module are accepted, and the header of the file must agree with the registry (Section 6.4). With `--summary-root`, the module instead rebuilds the summary table of all benchmarks.

The perceived-age comparison is a separate command, which takes the summary statistics, the chain file for the coordinate conversion, the reference panel and a new output directory. The four analysis scripts read the stored score directories and write to their own output folders. Their options set these folders and, where applicable, the number of bootstrap replicates, the random seed, the biological increments of the sensitivity analysis or the window of the regional decomposition.

**Configuration.** Table 6.6 shows where each kind of setting is kept, how it is changed and whether the manifests record it.

*Table 6.6. Configuration levels.*

| Level                                       | Main settings                                                                                                                                                                            | How they are changed                                     | Recorded in manifests                                                                          |
| ------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------- | ---------------------------------------------------------------------------------------------- |
| Configuration module (`pipeline/config.py`) | Domain gene and keyword lists, PubMed terms, Reactome pathways per domain, evidence tiers and thresholds, priority-score weights, priority-class fractions, default paths and LD settings | Editing the module                                       | No; they depend on the code version                                                            |
| Module constants                            | Biological increment of Step 12; benchmark registry; perceived-age thresholds, LD settings and bootstrap settings; request intervals for PubMed                                        | Editing the module                                       | Partly: the biological increment and the perceived-age settings are recorded                  |
| Environment variables                       | Data, results and cache folders; input and output files of Steps 1–9; PLINK 2 executable; reference panel and build; LD threshold and window; NCBI API key                             | Setting the variable before a run                        | Where a step uses them: Steps 8 and 11 record the reference panel and LD settings             |
| Per-trait settings files (JSON)             | Step 10: discovery GWAS, phenotype, build, effect type, units, effect file and its checksum, verification evidence. Step 11: reference panel and build, call-rate thresholds, LD threshold and window, sample lists, harmonisation evidence, domains | One file each, passed with `--score-config` and `--eligibility-config` | Yes, with the checksum of the file                                                             |
| Command-line options                        | Steps to run, Step 1 domains, cache use, checkpoint directories, biological weighting, benchmark selection; script options such as replicates, seed, increments and window             | On each call                                             | Partly: checkpoint paths and script options are recorded; `--domains` and `--no-cache` are not |

The scientific choices of the prioritisation, Steps 1 to 7, are concentrated in the configuration module, but not all thresholds are: the biological increment, the perceived-age settings and the benchmark registry are defined in the modules that use them, and the defaults of the Step 11 settings are set in Step 11. The environment variables allow the workflow to use data and tools in other locations without changes to the code, and they also set the LD threshold and window of Step 8 and the defaults of Step 11. Where Steps 8 and 11 to 13, the benchmarks and the analysis scripts record their settings, a run can be traced to them directly; Steps 1 to 7 write no manifest, so their settings can be traced only through the version of the code.

**Adding traits and benchmarks.** A new trait-specific score can be built without changes to the code if its discovery GWAS fits the supported formats: a study settings file, a curated effect extract with its checksum and, where needed, an eligibility settings file and harmonisation evidence. Step 10 accepts additive per-allele effects as signed betas, log-odds betas or odds ratios on GRCh37 or GRCh38. The candidates always come from the Step 7 ranking, so the trait is scored with the existing domains. A new published benchmark, by contrast, requires changes to the code: an entry in the registry of the benchmark module, which fixes the trait, domains, directions, weight type and matching mode, and possibly further matching or validation logic for the format of its scoring file. A different scoring file can therefore not be benchmarked simply by passing it with `--score-file`.

**Protection against overwriting.** The protection differs between parts of the workflow. Steps 1 to 9 write to fixed files in the results folder and replace earlier versions of these files when they are run again. Steps 10 to 13, the benchmark module and the perceived-age comparison refuse to write into an existing output directory. The four analysis scripts replace an existing output folder only when called with `--replace`, and only if its manifest shows that the same script wrote it (Section 6.3).

**Limitations.** Several analysis settings cannot be changed without editing the source code, including the domain definitions, the evidence tiers, the priority-score weights, the biological increment of the main workflow and the benchmark registry. An alternative setting, such as other priority-score weights, therefore cannot be tried from the command line. Where such a setting is not recorded in a manifest, it is documented only by the version of the code that produced the result. Of these settings, only the biological increment can be varied without editing the code, through the sensitivity analysis script (Section 5.8).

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

Describe how you check that the implementation behaves correctly, including component tests, integration tests, input validation, and handling of edge cases.

### Draft

The implementation was checked in three complementary ways: by automated tests on small inputs whose expected results are known; by validation checks in the code, which run on the real data at every execution; and by rerunning and comparing the affected results after each correction. These checks address whether the software does what it is specified to do. They do not establish the biological validity, predictive accuracy or clinical usefulness of the scores. The scientific evaluation, the agreement between scores, is described in Chapter 5.

**Automated tests.** The test suite comprises 433 tests in 21 test files, written with pytest and mostly organised by module. Most tests build their inputs inside the test, so that the expected result is known exactly. Three small fixture files, of eight to ten records each, imitate the formats of the GWAS Catalog, the Human Protein Atlas and the Reactome mapping. They use some real gene and variant identifiers, but their studies and values are invented. One regression test reads the stored Step 8 result. Table 6.7 groups the tests by what they check.

*Table 6.7. Kinds of automated tests.*

| Kind | What is checked | Example |
|---|---|---|
| Unit tests | Individual functions: parsing, evidence tiers, ranking, weights and statistics | A keyword matches whole words only; tied priority scores share a rank; the Fisher-z interval matches its closed form at ρ = 0 |
| Edge cases | Incomplete, malformed or ambiguous inputs, which must be rejected or recorded with a reason | Missing columns, invalid p-values, multi-SNP records, palindromic alleles, monomorphic variants, a missing r² that must not be read as independence |
| Integration tests | Steps 10 to 13 and the benchmark run in sequence on synthetic effects and a synthetic reference panel of six samples, converted to PLINK 2 format within the test | Step 12 scores equal a hand calculation; a checkpoint changed after it was written is rejected |
| Runner tests | The runner calls the right steps in the right order and passes on its options; most replace the step functions with stand-ins | By default the run stops after Step 9; a benchmark option is rejected unless Step 13 is part of the run |
| Web services | PubMed and UniProt are replaced by stand-ins that return predefined responses or failures | A cached answer is used without a new request; a failed request is recorded as a failure and not cached |
| Determinism and regression | Repeated runs give identical results, and corrected behaviour does not return | The clumping result does not depend on the order of the input rows or LD pairs; adding comparisons does not change a bootstrap interval; the stored Step 8 result still gives the reported panel counts |

The integration tests exercise the real code of Steps 10 to 13, but only on these synthetic inputs. No automated test runs the complete workflow from Step 1 on the original data. Likewise, the stand-ins for PubMed and UniProt test how the code handles responses, cached answers and failures, not the availability or content of the services themselves.

On the computer that produced the results (Python 3.13.7, PLINK v2.0.0-a.7.10), all 433 tests passed, and the style check (ruff) reported no issues. Twenty-one tests require PLINK 2 and are skipped when it is not installed; with PLINK 2 removed from the search path, 412 tests passed and 21 were skipped. These figures were confirmed on 16 December 2026.

**Continuous integration.** The tests and the style check run automatically through GitHub Actions on every push to the main branch and on every pull request that targets it, on Python 3.10, 3.11 and 3.12. Each run tests the state that was pushed, not every intermediate commit. The large databases are not downloaded and PLINK 2 is not installed in this environment, so the 21 PLINK 2 tests are skipped there.

**Validation in the code.** The tests check the code on constructed inputs; the validation checks protect the real analysis. They lead to one of three outcomes, depending on the problem:

- *The run stops* when an input is malformed or inconsistent. Examples are missing columns, duplicate identifiers and values outside their valid range. Further examples are a genome build that contradicts the configuration and a file that differs from the checksum recorded for it. The run also stops when the reference genotypes change during a run, when PLINK 2 does not use exactly the variants and samples passed to it, when an r² required by Step 8 is missing, and when the Step 8 table is internally inconsistent (Section 6.4). Checksums are verified where a step reads the checkpoint or manifest of an earlier step: in Steps 9 to 13 and the benchmarks. Steps 1 to 8 do not verify the files of their predecessors (Section 6.3).
- *An item is excluded and recorded* when it fails a criterion but the run can continue. Examples are variants that fail allele harmonisation or reference matching, samples or variants with a low call rate, and published variants that cannot be matched. Each appears with its reason in an audit table.
- *A value is kept with a status* when it is unusable for one purpose but should not remove the candidate. Invalid or missing GWAS p-values, for example, are ranked after all valid ones. A failed web request is recorded as such and scored 0. Candidates without a unique reference record remain in the Step 8 table with their own status.

**Corrections and regression tests.** The corrections to Steps 1 to 9 are documented in a correction log and summarised in Appendix X. The log contains three kinds of change:

- corrections of implementation errors, such as substring matching of trait keywords and the treatment of multi-SNP records;
- changes to the method, such as domain-specific pathway scoring and the revised eQTL and pQTL rules;
- one extension of the input data, from 11 to 33 deCODE protein files.

Each of the four code changes was committed together with new or revised tests of the corrected behaviour; the data extension required no code change. After each change, the affected steps and the steps after them were rerun. The numbers of candidates and panel SNPs before and after were recorded, and for the two Step 3 changes also the effect on benchmark agreement. Together, the tests guard against the return of a corrected error, and the before-and-after comparison shows how far each change affected the results.

**Checks in the analyses.** The analysis scripts compare their results with the stored pipeline outputs before they write anything, and stop if these disagree (Section 5.5). Two examples show the two kinds of comparison:

- In the biological sensitivity analysis, the score at increment 0 must equal the GWAS-weighted score exactly.
- The agreement at the default increment must reproduce the stored benchmark agreement within a numerical tolerance of 10⁻¹².

The regional decomposition and the scoring comparison similarly check, within stated tolerances, that they reproduce the stored GWAS-weighted scores or their agreement before they use them. The split of a score into regional and outside parts is not counted as a check, because the two parts add up to the full score by construction.

**Limitations.** Test coverage, the share of the code executed by the tests, was not measured, so the extent of untested code is unknown. Python 3.13, which produced the reported results, is not part of the automated runs, and neither are the PLINK 2 tests; both were run only locally. The tests use small constructed inputs, which cover the cases that were anticipated but cannot represent every input that the real resources may contain.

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

Explain installation, dependency management, environment setup, versioning, and user documentation. Describe how another researcher can execute the workflow consistently.

### Draft

The workflow is distributed as a Git repository and is designed to run from a local copy of it: every command is started from the top-level folder of the repository. The repository contains the source code, the tests, the documentation, the configuration and per-trait settings, the curated effect extracts and the results reported in this thesis (Section 5.9.1). It does not contain everything needed to repeat the analysis. The raw inputs, the reference genotypes, the published scoring files and some large intermediate files must be obtained or regenerated separately.

**Installation.** A virtual environment is created with Python 3.10 or later, and the dependencies are installed from the requirements file; a second requirements file adds the test and style-check tools. The Makefile provides short commands for these tasks and for running the tests, the style check and Steps 1 to 9. The file `pyproject.toml` records the package name, version, required Python version, licence and dependency ranges. It contains no build configuration, and installation as a Python package is neither documented nor tested. PLINK 2 is installed separately and is found as described in Section 6.6. The permitted dependency versions and those recorded for the reported analyses are given in Section 6.5.

**External data and reference panel.** The raw inputs listed in Section 5.9.1 are downloaded from their sources and placed in the data folder under the file names given in the README, or named through environment variables. The per-trait settings, the curated effect extracts and the evidence tables of Steps 2 to 5 are part of the repository. The reference panel is prepared by a shell script in the repository from three files of the PLINK 2 resources page, which hold the 3,202 individuals of the 1000 Genomes high-coverage collection. The script extracts the 633 individuals of the European super-population and checks their sample identifiers and populations. It then validates the resulting PLINK 2 fileset and writes sample and variant counts. The analyses use the 525 pedigree founders among these 633 individuals (Section 5.2). The SHA-256 checksums of the three prepared genotype files are stored in the repository, so a rebuilt panel can be compared with the one used here. No download date or upstream checksum was recorded for the original files. A rebuilt panel can therefore be shown to be identical to the prepared files, but the original downloads cannot be authenticated as a particular upstream release.

**Documentation.** The documentation is kept in the repository as Markdown files (Table 6.8).

*Table 6.8. User documentation in the repository.*

| Document | Location | Content |
|---|---|---|
| README | Repository root | Layout, requirements, setup, input data and their sources, reference-panel setup, commands for Steps 1 to 9, one trait example and the analysis scripts, tests and main results |
| Benchmark guides | `data/*/README.md` (four) | For each trait: discovery GWAS and published score, how the effects were extracted and checked, and the commands for its scores and benchmark |
| Method notes | `docs/` (four) | Prioritisation and ranking, LD clumping, panel assembly and benchmark confidence intervals |
| Correction log | `docs/corrections.md` | The five changes to Steps 1 to 9, with counts before and after and the corresponding commits |
| Reference panel guide | Reference panel folder | Origin of the genotype files, preparation, audit files and checksum check |
| Docstrings and `--help` | Modules and scripts | Purpose, inputs, outputs and options |

The README is the entry point. For the traits other than skin colour, it refers to the benchmark guides, which hold the commands for each trait; the second biological runs for skin colour and tanning are documented in the pigmentation guide. The documentation is not yet fully consistent with the code and with this thesis in every detail; known discrepancies are listed for correction before submission.

**Versioning.** The source code and the results were tracked with Git throughout development and hosted on GitHub. The package version, 1.0.0, is not linked to a specific commit, and no release tag or archived version exists yet, so the version number alone does not identify the code behind the thesis results. Because results and code are kept in the same repository, the Git history shows which committed code was current when a result was committed. It does not establish that the result was produced with exactly that code, for example if it was generated before uncommitted changes were committed. The correction log documents the changes that altered the results of Steps 1 to 9, not every change to the code. The version used for this thesis is [release tag or commit, and DOI if archived; to be determined] (Section 5.9.1).

**Reproducing the results.** The analysis is reproduced in the following order:

1. Install the environment and PLINK 2, obtain the raw inputs and prepare the reference panel.
2. Run Steps 1 to 7: candidate selection, the five evidence layers and the ranking.
3. Run Steps 8 and 9 to build the domain candidate panel. This branch is independent of the next step, which also starts from the Step 7 ranking.
4. For each of the nine benchmark traits, run Steps 10 to 13 and the benchmark against the published score with the commands in the trait's benchmark guide. For seven traits, Step 12 is run with biological weighting; for skin colour and tanning, Steps 12 and 13 are run a second time with biological weighting from the same Step 11 checkpoint. The nine traits give ten trait–domain comparisons, because actinic keratosis is scored in two domains: eight primary comparisons and two sensitivity comparisons for IL-6 and LOX-1 (Section 5.5).
5. Rebuild the benchmark summary.
6. Run the analysis scripts: the confidence intervals and figures, the biological sensitivity analysis, the lead-SNP and top-k comparison, and the regional decomposition with windows of 500 kb and 1 Mb.
7. Run the perceived-age comparison, which is separate from the benchmark analyses and needs its own summary statistics and chain file.

**Reproducing alongside the stored results.** A fresh copy of the repository already contains the reported results, and the workflow does not overwrite them silently: Steps 10 to 13, the benchmark and the perceived-age comparison require new output directories, and the analysis scripts replace their own output only with `--replace` (Section 6.6). An independent reproduction should therefore write to a new folder and leave the stored results unchanged. Steps 1 to 9 write to the results folder, which can be redirected by an environment variable, and Steps 10 to 13 to a new score directory for each trait. The manifests of the stored checkpoints record absolute paths on the computer that produced them, and some later steps follow these paths. The benchmark module, the biological sensitivity analysis and the regional decomposition therefore cannot be run on the stored checkpoints on another computer. They need checkpoints produced on that computer. The regional decomposition also needs the variant-matching audits of the benchmarks, most of which are not kept in the repository because of their size, and these are regenerated only by running the benchmarks again. The confidence-interval and figure script and the lead-SNP comparison read only stored tables, through paths relative to the score folder.

**Stored evidence and a complete rerun.** Steps 6 and 7 can be rerun from the evidence tables of Steps 2 to 5 stored in the repository, without repeating the evidence collection. Steps 8 and 9 then additionally need the reference panel and PLINK 2. This reproduces the reported ranking and panel from the same evidence. A complete rerun of Steps 1 to 5 at a later date repeats the evidence collection instead, and may give different evidence scores and a different ranking. The GWAS Catalog and the other databases are updated, their versions and download dates were not recorded (Section 5.2), and PubMed and UniProt are queried at run time. The local cache of these queries is not part of the repository.

**Checking a reproduction.** Where a manifest or report records a checksum, a matching SHA-256 checksum shows that a file is byte-identical to the reported one. Checksums are not recorded for every file: Steps 1 to 7 write no manifests, Step 9 records its input checksum in a report, and the steps verify only some of the recorded checksums automatically (Section 6.3). Byte identity is also a stricter criterion than agreement of the results. Manifests and logs of equivalent runs differ in their local paths, their PLINK 2 logs and, where recorded, their software versions, while the result tables may still agree. The bootstrap uses a fixed seed and a new random-number generator for each comparison (Section 6.4), so it is repeatable under the same software conditions; with other library versions, the intervals may differ slightly (Section 6.5).

**Limitations.** Three properties of the current setup limit how easily and how exactly the results can be reproduced:

- *No single command.* The analysis needs several documented commands. The trait commands are spread across four benchmark guides and must be repeated for each trait. No script runs the whole analysis in one step.
- *Version ranges instead of exact versions.* The Python dependencies are specified as version ranges, and no lock file of exact versions was kept. An installation made later can receive other versions within the ranges, and the saved analyses themselves record different library versions (Section 6.5).
- *No captured environment.* No container or environment file captures the operating system, Python, the dependencies and PLINK 2 together. PLINK 2 is installed by hand; its version is recorded in the manifests of the steps that call it, but it is not enforced.

Further limitations follow from the points above: the absolute paths in the stored checkpoints, the benchmark audits that are not kept in the repository, the unrecorded versions and download dates of the external data, including the reference panel, and the missing release identifier. Together, the stored checkpoints, manifests, audit tables and checksums allow most reported results to be traced to their inputs and settings, and the prepared reference panel to be identified exactly. This traceability is incomplete where checksums or settings were not recorded, notably in Steps 1 to 7. Exact repetition depends on obtaining the same external data and software, which the current setup does not guarantee.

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

### Draft

AI tools were used to support the implementation, the documentation and the drafting of parts of this thesis. Table 6.9 lists the tools, the model where it is recorded, the period of use and the tasks. Responsibility for the analytical decisions, the code, the results and the text remained with the author.

*Table 6.9. AI tools used in this thesis.*

| Tool | Model | Period of use | Use |
|---|---|---|---|
| Claude Code (Anthropic) | Claude Opus 5.5 | 6–16 December 2026 | Implementation, tests, reruns of analyses, documentation, and drafting and revision of Chapters 5 and 6 |
| GitHub Copilot coding agent | Not recorded | 16 November – 6 December 2026 | Three changes: a compatibility fix with input checks in the domain ranking, updated test expectations, and formatting required by the style check |
| Codex (OpenAI) | Not recorded | [period] | [use] |

The periods are taken from the Git history, in which each commit an AI tool contributed to names the tool as co-author, with the exceptions described below. [Add any use that is not recorded in the Git history.]

**Code and analyses.** Claude Code worked in the repository at the author's request. It is named as co-author of 29 of the 62 commits in the main history, excluding merge commits, made between 6 and 15 December 2026. Four further commits, made on 16 December, were also prepared with Claude Code but carry no co-author entry. The work included:

- new analyses and checks, among them the additional benchmark traits, the biological-increment sensitivity analysis, the perceived-age comparison, the strongest-SNP baseline, the regional decomposition and the bootstrap intervals;
- the corrections of Steps 1 and 3 listed in the correction log, and the reruns of the affected steps;
- tests for these changes;
- documentation: the README, the method notes, the benchmark guides and the correction log.

The GitHub Copilot coding agent contributed to three changes. The first added input checks to the domain ranking and a compatibility module between Steps 6 and 7; the module was removed later. The second updated test expectations and the reported counts after a data refresh, and the third reformatted code to pass the style check. [Describe what Codex was used for.]

**Thesis text.** Claude Code was used to draft Chapters 5 and 6 section by section and to revise the drafts in later review rounds. Each draft was based on the review notes for that section, the author's answers to open questions, the code, the results and the Git history. The author reviewed and revised the drafts and decided what was kept. [Confirm. State whether AI tools were used for any other chapter, for figures, for language editing only, or not at all.]

**Verification.** The output of the AI tools was checked in the same ways as code and text written without them (Section 6.7):

- *Code* was run through the automated tests and the style check, locally and in continuous integration. The corrections and the new analyses were committed together with new or revised tests on small inputs with known results.
- *Results*: after each correction to Steps 1 to 9, the affected steps were rerun, and the effect on the numbers of candidates and panel SNPs was recorded in the correction log. The analysis scripts check that they reproduce the stored pipeline outputs before using them.
- *Statements in the text* about the workflow were checked against the code, the results and the Git history. This uncovered incorrect statements in the review notes, in the code documentation and in the AI-generated drafts themselves, which were then corrected. For example, the code documentation stated that all three weighting methods always run, although the biological weighting is optional. One draft described a test of the pipeline runner that does not exist.
- *References* were checked against the original publications. [Confirm.]

**Responsibility.** The scientific decisions were made by the author. These include the choice of the eight domains and their genes and keywords, and the evidence layers, thresholds and weights. They also include the choice of the benchmark traits and published scores, and the interpretation of the results. The AI tools carried out tasks within these decisions and proposed changes, which the author accepted, changed or rejected.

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
