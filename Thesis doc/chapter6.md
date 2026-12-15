# 6. System Design and Implementation

Describe the tool or pipeline you developed, how it works, and the reasoning behind its design.

> Key for the review bullets below: **Cover** = content to write; **Files** = where the facts live; **FLAG** = outdated, missing or inconsistent; **QUESTION** = a decision whose rationale I could not find in the repository. Delete this block and the bullets once the text is drafted.
>
> How this chapter divides the work with chapter 5: chapter 5 says *what* is computed and why (biology, thresholds, statistics); chapter 6 says *how* the software does it. Refer back to chapter 5 for parameter values rather than repeating them.

## 6.1. Requirements and Design Goals

Define what the system must do and the qualities it should have, such as reliability, usability, speed, or compatibility with existing tools.

### Draft

The requirements of the system were not fixed in full at the outset. The project began as an extension of an existing SNP-prioritisation workflow (Pfister, 2026), and its requirements and quality goals emerged during development. They grew as the workflow was extended from prioritisation to trait scores and benchmarks, and as errors found along the way showed which safeguards were needed (Appendix X). This section states them as they stand in the final system.

**Functional requirements.** The system must:

1. read the complete GWAS Catalog association file (about 550 MB) and extract the associations that match the eight biological domains (Section 5.3);
2. annotate each candidate with five evidence layers, drawn from local files and two web services (Section 5.4);
3. rank the candidates within each domain, clump them in that order, and assemble the final panel;
4. turn the ranked candidates into trait scores: curate the GWAS effects, check the eligibility of each variant, and compute and standardise three versions of each score in the reference sample;
5. compute published polygenic scores in the same sample and measure their agreement with the trait scores (Sections 5.7 and 5.8);
6. support follow-up analyses that read the results without changing them.

**Quality goals.** Table 6.1 lists the qualities the system was designed to have and the mechanism that provides each of them.

*Table 6.1. Quality goals and how they are achieved.*

| Goal | Meaning in this system | Mechanism |
|---|---|---|
| Reproducibility | The same inputs give the same outputs, and every result can be traced to its inputs. | Manifests with SHA-256 hashes from Step 8 onwards; fixed bootstrap seed; scoring steps refuse to write into an existing output directory; follow-up analyses overwrite only when explicitly asked to |
| Traceability | No candidate, variant or sample disappears without a recorded reason. | Audit tables next to each output, such as the panel audit and the eligibility audit; a separate ledger for multi-SNP records |
| Transparent choices | Every threshold and weight can be found and changed in one place. | Named constants in a configuration module and per-trait settings files, documented as adjustable heuristics rather than established values |
| Fail rather than guess | Inconsistent or ambiguous input stops the run instead of being resolved silently. | Checks for required columns, unique identifiers, valid scores and matching upstream hashes, which raise an error |
| Modest hardware | The full analysis runs on a single computer without a cluster. | The Catalog is read in chunks of 200,000 rows; files are hashed in 8 MB blocks; the largest published scores are matched one chromosome at a time |
| Compatibility | Inputs and genotype computations use established formats and tools. | GWAS Catalog, GTEx and PGS Catalog files read as distributed; PLINK 2 for all genotype operations |
| Robustness to web services | Repeated runs do not depend on, or overload, external services. | PubMed requests limited to about 3 per second (10 with an API key); PubMed and UniProt results cached locally |

Several of these goals were sharpened in response to specific problems. For example, GWAS Catalog records describing haplotypes or SNP–SNP interactions were at first treated like single-SNP associations, so that a joint p-value could decide which SNPs were selected. After the correction, such records are kept in a separate ledger and never enter the selection (Section 5.3; Appendix X), which is one source of the traceability goal.

**Out of scope.** The system is a command-line research tool for a single user. It has no graphical interface and is not a web service. It does not use individual-level phenotypes, and it does not fit or train any model: all weights come from published GWAS results or from fixed rules (Chapter 5).

### Notes for 6.1 (delete before submission)

- **QUESTION: the earlier workflow (Pfister, 2026).** Master_Thesis_V3 says the thesis "extends the existing SNP-prioritisation workflow (Pfister, 2026)". The draft repeats this. Which parts existed before the thesis? I'd guess Steps 1–7, or a version of them. This matters for 6.4, where your own contribution has to be distinguished from earlier work. One sentence here, such as "Steps 1–7 were adapted from …; Steps 8–13 and the benchmarks were developed for this thesis", would settle it.
- **Example of a sharpened goal: checked.** I first used the overwrite protection and hash sealing as the example, but [docs/corrections.md](../docs/corrections.md) doesn't mention either, so I replaced it with correction 2, the multi-SNP records of 5 Dec, which is documented. The link "one source of the traceability goal" is my interpretation; please confirm it.
- **UniProt is cached but not throttled:** only the PubMed client waits between requests (`DELAY_WITHOUT_KEY = 0.34` s, `DELAY_WITH_KEY = 0.11` s in [pipeline/pubmed_client.py](../pipeline/pubmed_client.py)). The table says so.
- **"Single computer" rather than "laptop":** the review bullet said "laptop-scale". I don't know what machine you used, so the draft says "a single computer without a cluster". Change it to "laptop" if that's accurate.
- **Fail rather than guess** is a new goal I added. It's well supported in the code (many `ValueError` checks, for example `validate_snps` in [pipeline/snp_priority_score.py](../pipeline/snp_priority_score.py)), and it answers the "reliability" part of the guidance text.
- **Broken links in this file:** the review bullets were written when chapter6.md was at the repository root, so their links (for example `pipeline/config.py`) no longer resolve from `Thesis doc/`. The 6.1 notes use `../`. Tell me if you want the other sections' links fixed; I haven't changed them.

## 6.2. Design Overview and System Architecture

Present the main components and their relationships. Explain the overall design and major architectural decisions, supported by a diagram.

### Draft

The system is a Python package of step modules, run in sequence by a command-line runner, with PLINK 2 as the one external program. Results are exchanged between steps as files. Separate modules and scripts compute the benchmarks and the follow-up analyses from the finished results. Figure 6.1 shows the components and how they depend on each other.

*Figure 6.1 (to draw): software architecture. The runner calls the step modules, which share the configuration and helper modules. The annotation steps call the PubMed and UniProt services through their clients and read the local databases. The LD clumping, scoring and benchmark modules call PLINK 2. The benchmark module, the perceived-age modules and the analysis scripts read the results directory and write to their own folders.*

**Components.**

- *Runner.* A single script runs Steps 1 to 13 in order. Command-line options select the first and last step to run; by default it stops after Step 9.
- *Step modules.* Each step is a module of its own, which can also be run directly from the command line. Steps 1 to 9 select, annotate and rank the candidates and build the panel; Steps 10 to 13 build and standardise the trait scores.
- *Configuration and helpers.* A configuration module holds the domain definitions, evidence tiers, weights, thresholds and default file paths. A helper module provides the functions used by several steps, such as reading tables, splitting gene fields and hashing files.
- *Web-service clients.* Two clients query PubMed and UniProt, wait between requests where the service requires it, and cache the answers locally.
- *Benchmark module.* One module computes a published score in the reference sample and measures its agreement with the trait scores. A registry inside it describes each of the nine published scores: trait, domain, direction, declared weight type and matching mode.
- *Perceived-age modules.* Three modules prepare the perceived-age summary statistics, run the scoring steps on them and carry out the comparison (Section 5.7.1).
- *Analysis scripts.* Four scripts compute the confidence intervals and figures, the sensitivity analysis, the top-k comparison and the regional decomposition.
- *External program.* PLINK 2 performs all operations on genotype files: subsetting samples and variants, computing allele frequencies and LD, and summing weighted dosages.

**Structure of the workflow.** The steps are not a simple chain. Steps 2 to 5 each read the candidates of Step 1 and add one evidence layer, and Step 6 joins their results. After the ranking of Step 7, the workflow splits into two branches (Section 5.1). Steps 8 and 9 clump the ranked candidates into the panel. Steps 10 to 13 build the trait scores from the same ranked candidates and are run once per trait, each time with a settings file that names the trait's GWAS source. Because the runner executes the steps in a fixed order, these dependencies are always met.

**Architectural decisions.**

- *Plain runner instead of a workflow manager.* A plain Python runner was sufficient, because the main analysis follows a defined sequence and individual steps can be rerun with command-line options. A workflow manager such as Snakemake or Nextflow mainly pays off when many independent jobs must be scheduled, rerun selectively or distributed across machines. Here the dependencies are few and fixed, and the full analysis runs on a single computer.
- *Files as the interface between steps.* Each step writes tab-separated tables, reports and audits to the results directory, and the next step reads them from there. Every intermediate result can therefore be inspected, compared between runs and kept under version control, and a single step can be rerun without repeating the earlier ones.
- *Panel and scoring as separate phases.* Steps 1 to 9 run by default and need no trait information. Steps 10 to 13 are run on request for each trait, and they hand over to each other through checkpoint directories that are never overwritten. A new trait can thus be added without rerunning the prioritisation, and each trait's scores remain tied to the ranking they were built from.
- *Genotype operations delegated to PLINK 2.* Reading genotypes, computing LD and summing dosages are left to PLINK 2, a widely used and tested program, rather than reimplemented. The parts specific to this study, such as clumping in order of biological rank, are written in Python on top of PLINK's output.
- *Configuration in code, overridable for paths.* Thresholds, weights and domain definitions are named constants in the configuration module. File locations, the PLINK 2 executable and the LD parameters can be changed through environment variables without editing the code. Trait-specific choices are kept in per-trait settings files.
- *Analyses that do not touch the pipeline.* The benchmark module, the perceived-age comparison and the analysis scripts read the finished results and write to their own folders. A follow-up analysis cannot change a pipeline result, and it can be rerun on its own.

### Notes for 6.2 (delete before submission)

- **Your answer** is the first sentence of "Plain runner instead of a workflow manager", in your words. The second and third sentences are my additions. They say when a workflow manager *would* pay off, which pre-empts the obvious examiner question. Keep them or drop them.
- **Correction to the review bullet:** it said "each step reads the previous step's TSV". In fact:
  - Steps 2–5 all read the Step 1 output (`--filtered-snps`, default `config.STEP1_OUTPUT`), and Step 6 joins the Step 3 table with the Steps 2, 4 and 5 tables.
  - Step 10 reads the Step 7 table (`--candidates`, default `config.STEP7_OUTPUT`), not Step 9's.

  The draft describes the real structure.
- **Figure 6.1 is not drawn yet.** It could be combined with Figure 5.1, the workflow diagram, which is also not drawn. Suggestion: Figure 5.1 shows the data and analysis flow, and Figure 6.1 the software components. I can draw either in Python, which gives a PDF/PNG you can insert, or as a Mermaid or Graphviz source you can edit. Tell me which.
- **Two modules not mentioned in the old bullets:** `reference_samples.py` (identifies and freezes the reference samples, used by Step 11) and `score_figures.py` (the Step 13 figures). The draft covers them under "Step modules" without naming them. Name them if you want 6.2 to be complete at module level; otherwise 6.3/6.4 can name them.
- **Out of date in the code (not changed):**
  - the runner's step labels still say "(2.1) … (2.5)", the old Methods numbering;
  - its docstring says "skin-aging and longevity";
  - Step 13's label says "and generate thesis figures", although the thesis figures come from `scripts/thesis_figures.py`; Step 13 writes its own score figures.

  All three are cosmetic. Fix them before the release tag if you like.
- **Module name:** the benchmark module is called `pgs001897_benchmark.py`. The draft calls it "the benchmark module" and avoids the file name, as decided in the 5.7 notes.

## 6.3. Data Flow and Processing Pipeline

Trace data through the system, showing inputs, processing stages, intermediate outputs, and final results. Identify important formats and interfaces.

- **Cover:** a step table with columns for step, module, input(s), output file and key columns added. The README step tables already hold most of this ("Pipeline steps" and "Trait-specific genetic scores and benchmarks" in [README.md](README.md)).
- **Cover:** the input formats:
  - GWAS Catalog: TSV.
  - HPA: TSV.
  - GTEx v10 significant pairs: parquet (`*.signif_pairs.parquet` in [data/GTEx_eQTL/](data/GTEx_eQTL/)).
  - deCODE: gzipped TSV.
  - Reactome: TXT.
  - PubMed: JSON via NCBI E-utilities. UniProt: REST API.
  - 1000 Genomes EUR reference panel: a PLINK 2 fileset (`European GRCh38 reference panel/output/1000G_EUR_hg38.*`).
  - PGS Catalog harmonised GRCh38 scoring files.
  - Per-trait settings JSON and effect TSVs in `data/*_benchmark/` and [data/ageing_domain_benchmarks/](data/ageing_domain_benchmarks/).
- **Cover:** the intermediate and final outputs:
  - Steps 1–9: numbered TSVs `01_…` to `09_…` in [results/](results/), with reports and audits alongside.
  - Steps 10–13: run directories under `results/scores/<trait>/` containing `10_effects/`, `11_eligibility/`, `12_raw_scores/`, `13_standardized/` and `benchmarks/`.
  - Follow-up analyses: `results/thesis_figures/`, `results/biological_sensitivity/`, `results/scoring_comparison/`, `results/regional_overlap*/` and `results/scores/perceived_age/`.
- **Cover:** the interfaces between steps:
  - The join key is `SNP` (rsID). The other shared columns include `PRIMARY_DOMAIN`, `DOMAIN_TAGS`, `DOMAIN_RANK` and `DOMAIN_PERCENTILE`.
  - Tables are read as strings (`read_snp_table`, `dtype=str`), and each step parses only the numbers it needs.
  - Steps 10–13 hand over through checkpoint directories (`--eligibility-input`, `--scores-input`).
- **Cover:** the manifest as an interface:
  - Fields include `generator`, `inputs_sha256`, `outputs_sha256`, `software` and the parameters (example: `results/thesis_figures/manifest.json`).
  - Downstream steps verify upstream hashes. For example, [pipeline/score_eligibility.py](pipeline/score_eligibility.py) checks the Step 7 hash, and [pipeline/paired_scores.py](pipeline/paired_scores.py) checks the output hashes of its checkpoint.
- **Cover:** the local cache in `.cache/`: `pubmed_hit_counts.json`, `gene_to_uniprot.json`, and the UCSC `hg19ToHg38.over.chain.gz`.
- **FLAG (outdated):** the [run_pipeline.py](run_pipeline.py) docstring still maps steps to old Methods section numbers "(2.1) … (2.5)", and it describes the pipeline as "skin-aging and longevity". The `description` field in [pyproject.toml](pyproject.toml) does the same. Neither matches the thesis framing or numbering. I have not changed either file.
- **FLAG:** the GTEx files are parquet while every other input is TSV. Say so in the text, because it is the reason `pyarrow` is a dependency.

## 6.4. Detailed Algorithm and Component Design

Explain the internal logic of your main components and any new algorithms. Use pseudocode, equations, or diagrams where they clarify your contribution.

- **Cover:** the main components, in pipeline order:
  1. **Domain matching and deduplication** ([pipeline/filter_gwas_catalog.py](pipeline/filter_gwas_catalog.py)):
     - Whole-word regexes match the gene lists against the mapped and reported gene fields, and the keyword lists against the trait.
     - The catalog is scanned in chunks and hashed in the same pass.
     - Each SNP keeps its lowest-p-value association. Ties are broken by fixed record fields, then by domain order.
     - Every matched domain is collected in `DOMAIN_TAGS`.
     - Multi-SNP records go to a separate ledger.
  2. **Evidence-tier scoring and priority score** ([pipeline/snp_priority_score.py](pipeline/snp_priority_score.py)): give the equation once and refer to chapter 5 for the values.
  3. **Within-domain competition ranking and percentile** ([pipeline/domain_ranking.py](pipeline/domain_ranking.py)).
  4. **Biology-first LD clumping** ([pipeline/ld_clumping.py](pipeline/ld_clumping.py)):
     - PLINK 2 (`--r2-unphased`) supplies pairwise r² within each domain.
     - Python then selects SNPs greedily in order of biological rank. This differs from PLINK's `--clump`, which orders SNPs by p-value.
     - SNPs that are missing, ambiguous or unevaluable get explicit statuses and are not silently dropped.
     - This is the main methodological difference from standard clumping and deserves pseudocode or a figure.
  5. **Panel assembly with invariant checks** ([pipeline/final_candidate_panel.py](pipeline/final_candidate_panel.py)): `_require` checks, for example that every clumped SNP's index SNP is retained in the same `PRIMARY_DOMAIN`.
  6. **Allele harmonisation and eligibility** ([pipeline/score_eligibility.py](pipeline/score_eligibility.py)):
     - Variants are matched on GRCh38 position, REF and ALT.
     - Strand flips and palindromic SNPs are handled explicitly.
     - Call-rate filters are applied, then within-trait clumping.
  7. **Paired scoring** ([pipeline/paired_scores.py](pipeline/paired_scores.py)):
     - Three weight vectors (weighted, equal, biological) are applied to one dosage matrix.
     - Missing dosages are imputed with the reference allele frequency.
     - The biological multiplier is applied per SNP.
  8. **Benchmark matching** ([pipeline/pgs001897_benchmark.py](pipeline/pgs001897_benchmark.py)):
     - Unique allele pairs are matched in position batches.
     - Effect direction is aligned, including the reverse-direction flag.
     - Scores with "NR" weights are handled separately.
- **Cover:** the bootstrap design ([scripts/thesis_figures.py](scripts/thesis_figures.py), [scripts/biological_sensitivity.py](scripts/biological_sensitivity.py)):
  - Each comparison gets its own `np.random.default_rng(seed)`, so an interval does not depend on which other comparisons were run.
  - This is tested in [tests/test_thesis_figures.py](tests/test_thesis_figures.py) (`test_intervals_do_not_depend_on_other_comparisons`).
- **QUESTION:** which of these components do you consider your own contribution, and which are standard practice? I suggest pseudocode only for items 1, 4 and 7, and prose for the rest.
- **Note:** the domain-order tie-break in item 1 is never used in the reported run, because no Catalog record matched more than one domain (see chapter 5, section 5.3).

## 6.5. Implementation and Technology Choices

Describe the programming languages, libraries, frameworks, and storage solutions used. Explain choices that materially affect the system.

- **Cover:** the language: Python ≥ 3.10 (`requires-python` in [pyproject.toml](pyproject.toml)). Results were produced on Python 3.13.7, and CI tests 3.10–3.12.
- **Cover:** the libraries and tools:
  - pandas for tables.
  - NumPy for the bootstrap and scoring.
  - pyarrow to read the GTEx parquet files.
  - requests for PubMed and UniProt.
  - matplotlib for figures.
  - PLINK v2.0.0-a.7.10 (29 Sep 2026), an external binary located through the `PLINK2` environment variable.
  - Development only: pytest and ruff.
- **Cover:** storage: flat files only (TSV, gzipped TSV, JSON manifests, PLINK 2 filesets) and no database, which keeps outputs diffable and inspectable. Large raw inputs are gitignored, for example `published_PGS/**/*.gz`, the perceived-age summary statistics and the benchmark variant audits.
- **Cover:** implementation choices that affect results:
  - Tables are read as strings to avoid silent coercion of floats, NA values or rsIDs.
  - p-values are parsed as `Decimal`, so very small p-values (such as 1E-300) compare exactly ([pipeline/filter_gwas_catalog.py](pipeline/filter_gwas_catalog.py), [pipeline/final_candidate_panel.py](pipeline/final_candidate_panel.py)).
  - Files are hashed as streams.
  - LD comes from PLINK 2 rather than a Python reimplementation.
- **FLAG:** dependencies are version ranges, not exact pins (for example `pandas>=2.0,<3.0` in [requirements.txt](requirements.txt)), and there is no lock file. Either describe them as bounded ranges (as chapter 5, section 5.9 now does) or generate a lock file for the thesis release.
- **FLAG (missing):** NumPy is imported directly ([scripts/](scripts/) and [pipeline/perceived_age_comparison.py](pipeline/perceived_age_comparison.py)) but is not listed in [requirements.txt](requirements.txt) or [pyproject.toml](pyproject.toml). It currently arrives only as a pandas dependency.
- **QUESTION:** why pandas plus PLINK 2 rather than, for example, Hail, scikit-allel or R/bigsnpr? A short reason is enough, such as lightweight, laptop-scale, or standard in PRS work.

## 6.6. User Interface and Configuration

Explain how a user runs and configures the system, whether through a command line, configuration file, notebook, or graphical interface.

- **Cover:** the command-line interface of [run_pipeline.py](run_pipeline.py):
  - `--domains` selects a subset of the eight domains.
  - `--start-from` and `--stop-after` select steps 1–13; by default the run stops after Step 9.
  - `--no-cache` re-queries PubMed and UniProt.
  - Steps 10–13 take `--score-config`, `--effects-output`, `--eligibility-config`, `--eligibility-output`, `--scores-output`, `--standardization-output` and `--biological-evidence STEP7 SKIN_EXPRESSION`.
  - Checkpoint inputs are `--effects-input`, `--eligibility-input` and `--scores-input`.
  - The skin-colour example in the README is a good worked example to quote.
- **Cover:** the standalone command-line tools:
  - `python -m pipeline.pgs001897_benchmark --score-id … [--score-file …]`
  - `python -m pipeline.perceived_age`
  - `python scripts/<analysis>.py --replace` (the regional-overlap script also takes `--window` and `--output`)
- **Cover:** the three configuration layers:
  1. [pipeline/config.py](pipeline/config.py): domain definitions, weights and thresholds.
  2. Environment variables:
     - Paths: `GWAS_PIPELINE_DATA_DIR`, `GWAS_PIPELINE_RESULTS_DIR`, `GWAS_PIPELINE_CACHE_DIR` and per-file overrides.
     - Tools and LD: `PLINK2`, `GWAS_PIPELINE_LD_REFERENCE_PREFIX`, `GWAS_PIPELINE_LD_R2_THRESHOLD`, `GWAS_PIPELINE_LD_WINDOW_KB`.
     - PubMed: `NCBI_API_KEY`, which raises the request rate from 3 to 10 per second.
  3. Per-trait JSON settings and eligibility files in the `data/*_benchmark/` folders and [data/ageing_domain_benchmarks/](data/ageing_domain_benchmarks/).
- **Cover:** the Makefile targets `venv`, `install`, `install-dev`, `test`, `lint`, `run` and `clean` ([Makefile](Makefile)).
- **Cover:** overwrite protection. Steps 10–13 refuse an existing output directory, and the follow-up scripts overwrite only with an explicit `--replace`.
- **FLAG (inconsistent):** the runner has dedicated flags for only two benchmarks (`--pgs001897-output`, `--pgs001937-output`); the other seven run through the standalone benchmark command. Describe both routes, or present the runner flags as a convenience.
- **FLAG:** apart from the LD parameters, thresholds can only be changed by editing `config.py`. This is a usability limitation worth one sentence.

## 6.7. Software Testing and Verification

Describe how you check that the implementation behaves correctly, including component tests, integration tests, input validation, and handling of edge cases.

- **Cover:** the test suite:
  - 433 pytest tests in 21 files in [tests/](tests/), mostly one file per module.
  - [tests/test_scoring_pipeline.py](tests/test_scoring_pipeline.py) runs Steps 10–13 end to end.
  - Fixtures are small sampled or synthetic inputs in [tests/fixtures/](tests/fixtures/): a GWAS Catalog sample, an HPA sample and a Reactome subset.
- **Cover:** the kinds of test:
  - Unit tests for parsing, tiering, ranking and weights.
  - Integration tests for the checkpoint hand-offs between Steps 10–13.
  - PLINK 2 tests on tiny reference datasets, skipped when `plink2` is not installed.
  - Mocked PubMed and UniProt calls.
  - Regression and determinism tests, for example the independent bootstrap seeding and the position batches using unique allele pairs.
- **Cover:** input validation in the code itself:
  - Required columns are checked; for example, missing GWAS Catalog columns raise `ValueError`.
  - Assembly labels are validated (`GRCh37` or `GRCh38` in [pipeline/gwas_effects.py](pipeline/gwas_effects.py)).
  - The panel step enforces `_require` invariants.
  - Upstream hashes are checked against their manifests.
  - Invalid p-values are ranked after all valid ones rather than dropped silently.
- **Cover:** continuous integration ([.github/workflows/ci.yml](.github/workflows/ci.yml)):
  - `ruff check` and `pytest` run on Python 3.10, 3.11 and 3.12.
  - CI runs on every push to `main` and on every pull request into it.
  - The real databases are deliberately not downloaded in CI.
- **Cover:** verification beyond the tests:
  - Each correction in [docs/corrections.md](docs/corrections.md) was fixed and rerun, and the before/after counts are logged.
  - Published-score SHA-256 hashes are recorded.
  - Matching statistics are written for every benchmark.
- **FLAG (missing):** CI does not test Python 3.13, the version that produced the results. Add 3.13 to the CI matrix, or state the mismatch.
- **FLAG (missing):** there is no coverage measurement. If you want a coverage figure in the thesis, it needs `pytest-cov`. Optional.
- **FLAG:** the test file `test_pgs001897_benchmark.py` carries the same misleading name as its module.

## 6.8. Packaging, Documentation, and Reproducible Execution

Explain installation, dependency management, environment setup, versioning, and user documentation. Describe how another researcher can execute the workflow consistently.

- **Cover:** installation: clone the repository, run `make install-dev` (or create a venv and `pip install -r requirements-dev.txt`), then install PLINK 2 separately ("Requirements" and "Setup" in [README.md](README.md)).
- **Cover:** data setup:
  - Download the raw inputs ("Input data" in [README.md](README.md)).
  - Build the reference panel (`European GRCh38 reference panel/output/README.md`).
  - Follow the per-domain benchmark READMEs: [pigmentation](data/skin_colour_benchmark/README.md), [inflammation](data/inflammation_benchmark/README.md), [oxidative stress](data/oxidative_stress_benchmark/README.md), [other domains](data/ageing_domain_benchmarks/README.md).
- **Cover:** documentation:
  - The README (repository layout, steps, commands, main results).
  - The method notes in [docs/](docs/): `biological_prioritization.md`, `ld_clumping.md`, `final_candidate_panel.md`, `benchmark_confidence_intervals.md` and `corrections.md`.
  - Module docstrings and the `--help` output of each command.
- **Cover:** versioning:
  - Git history on GitHub, with changes merged through pull requests (#6–#10).
  - Package version `1.0.0` in [pyproject.toml](pyproject.toml).
  - The correction log ties output changes to commits.
- **Cover:** reproducing the results:
  - Run order: Steps 1–9, then Steps 10–13 per trait, then the follow-up scripts.
  - Expected run times: about 18 minutes for the sensitivity analysis and about 5 minutes per regional-overlap run.
  - Compare the output hashes with the manifests.
  - The seeds are fixed.
- **FLAG (missing):** there is no release tag for the thesis version, and `1.0.0` is not tied to a commit. I suggest tagging the final commit (for example `thesis-v1.0`) and adding a Zenodo DOI (see 5.9.1).
- **FLAG (missing):** there is no container, conda environment file or lock file, and PLINK 2 is installed by hand. State this as a limitation, or add an environment file that pins Python and PLINK 2.
- **FLAG:** the manifests contain absolute local paths, which you decided to keep. Say that on another machine the hashes, not the paths, identify the inputs.
- **FLAG (missing):** no single command reproduces everything in the thesis (Steps 1–9, Steps 10–13 for all nine traits, the benchmarks and the scripts). The commands are spread across the README and four data READMEs. A command table in an appendix would close this gap.
- **QUESTION:** do you want to add a reproduction script or a lock file before submission, or describe the current state as a limitation?

## 6.9. Use of AI tools

- **Cover:** which tools were used, for what, and how their output was checked. From the git history:
  - 22 commits are co-authored by Claude (via Claude Code).
  - 3 commits are by the GitHub Copilot coding agent.
  - Codex also worked in this repository, on branches and checkpoints.
- **Cover:** the kinds of task: implementation and refactoring, tests, review passes, documentation, reruns of analyses, and support with thesis outlines and drafting. State which chapters, if any.
- **Cover:** how you kept responsibility:
  - You made all the analytical decisions: domains, thresholds, benchmark choice.
  - AI-written code was accepted only after review, tests and CI.
  - Outputs were checked against the manifests and the correction log.
  - Errors made by the AI tools were caught and documented, for example in [docs/corrections.md](docs/corrections.md).
- **Cover:** whether, and how far, AI tools were used for the thesis text itself, as your university's rules require.
- **QUESTION:** what is your institution's policy: required wording, a declaration form, an appendix? Should the section name model versions (for example Claude Opus 5.5) and the period of use?
- **QUESTION:** one commit has a human co-author, "Floriel". Who is this, and should their contribution be acknowledged here or in the acknowledgements?
