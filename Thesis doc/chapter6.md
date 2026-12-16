	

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

| Goal                       | Meaning in this system                                                               | Mechanism                                                                                                                                                                                            |
| -------------------------- | ------------------------------------------------------------------------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Reproducibility            | The same inputs give the same outputs, and every result can be traced to its inputs. | Manifests with SHA-256 hashes from Step 8 onwards; fixed bootstrap seed; scoring steps refuse to write into an existing output directory; follow-up analyses overwrite only when explicitly asked to |
| Traceability               | No candidate, variant or sample disappears without a recorded reason.                | Audit tables next to each output, such as the panel audit and the eligibility audit; a separate ledger for multi-SNP records                                                                         |
| Transparent choices        | Every threshold and weight can be found and changed in one place.                    | Named constants in a configuration module and per-trait settings files, documented as adjustable heuristics rather than established values                                                           |
| Fail rather than guess     | Inconsistent or ambiguous input stops the run instead of being resolved silently.    | Checks for required columns, unique identifiers, valid scores and matching upstream hashes, which raise an error                                                                                     |
| Modest hardware            | The full analysis runs on a single computer without a cluster.                       | The Catalog is read in chunks of 200,000 rows; files are hashed in 8 MB blocks; the largest published scores are matched one chromosome at a time                                                    |
| Compatibility              | Inputs and genotype computations use established formats and tools.                  | GWAS Catalog, GTEx and PGS Catalog files read as distributed; PLINK 2 for all genotype operations                                                                                                    |
| Robustness to web services | Repeated runs do not depend on, or overload, external services.                      | PubMed requests limited to about 3 per second (10 with an API key); PubMed and UniProt results cached locally                                                                                        |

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

The workflow was implemented as a Python package of 23 modules, a command-line runner and four analysis scripts, with PLINK 2 (Chang et al., 2015) as the only external program. Table 6.2 groups the modules by the scientific task they perform, in the order of the workflow; a full inventory with each module's inputs and outputs is given in Appendix Z. Figure 6.1 shows how the components depend on one another.

*Table 6.2. Modules grouped by scientific task.*

| Scientific task          | Steps  | Modules                                                                                                                         | Role                                                                                                                                             |
| ------------------------ | ------ | ------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------ |
| Candidate selection      | 1      | `filter_gwas_catalog`                                                                                                         | Extracts the associations that match a domain's genes and keywords, and keeps one association per SNP (Section 5.3)                              |
| Biological evidence      | 2–5   | `skin_expression`, `eQTL_pQTL`, `literature_evidence`, `pathway_evidence`, `pubmed_client`, `uniprot_mapping`       | Score each candidate on skin expression, eQTL and pQTL, literature and pathways; the two clients query PubMed and UniProt (Section 5.4)          |
| Prioritisation and panel | 6–9   | `snp_priority_score`, `domain_ranking`, `ld_clumping`, `final_candidate_panel`                                          | Combine the evidence into the priority score, rank within domains, clump in rank order and assemble the panel                                    |
| Trait score construction | 10–13 | `gwas_effects`, `reference_samples`, `score_eligibility`, `paired_scores`, `score_standardization`, `score_figures` | Curate the GWAS effects for one trait, select the reference samples and eligible variants, compute the three score versions and standardise them |
| Benchmarking             | –     | `pgs001897_benchmark`                                                                                                         | Computes a published score in the reference sample and its agreement with the trait scores (Section 5.7)                                         |
| Perceived-age comparison | –     | `perceived_age_source`, `perceived_age`, `perceived_age_comparison`                                                       | Prepare the perceived-age summary statistics, build the scores and run the comparison (Section 5.7.1)                                            |
| Shared infrastructure    | all    | `config`, `utils`                                                                                                           | Domain definitions, thresholds, weights and default paths; shared functions for reading tables, splitting gene fields and hashing files          |

The runner, `run_pipeline.py`, calls the modules of Steps 1 to 13 in order. Command-line options select the first and last step; by default the run stops after Step 9. The main module of each step can also be run on its own from the command line. The four analysis scripts compute the confidence intervals and summary figures, the biological-increment sensitivity analysis, the top-k comparison and the regional decomposition (Sections 5.5 and 5.8). PLINK 2 performs every operation on genotype files: selecting samples and variants, computing allele frequencies and LD, and summing weighted dosages.

*Figure 6.1 (to draw)*

*Figure 6.1. Software architecture. The runner calls the modules of Steps 1 to 13, which share the configuration and helper modules. The evidence modules read the local databases and query PubMed and UniProt. The clumping, scoring and benchmark modules call PLINK 2. The benchmark module, the perceived-age modules and the analysis scripts read the results and write to separate folders.*

**Structure of the workflow.** The steps do not form a simple chain. Steps 2 to 5 each read the candidates of Step 1 and add one evidence layer, and Step 6 joins their results. After the ranking of Step 7, the workflow splits into two branches (Section 5.1). Steps 8 and 9 clump the ranked candidates into the panel. Steps 10 to 13 build the trait scores from the same ranked candidates and were run once per trait, each time with a settings file that names the trait's discovery GWAS. Because the runner executes the steps in a fixed order, these dependencies are always met.

**Architectural decisions.** A plain Python runner was sufficient because the main analysis follows a defined sequence and individual steps can be rerun with command-line options. A workflow manager such as Snakemake or Nextflow mainly pays off when many independent jobs must be scheduled or distributed across machines. Here the dependencies are few and fixed, and the full analysis ran on a single computer.

The steps exchange their results as files. Each step writes tab-separated tables, reports and audits to the results directory, and the next step reads them from there. Every intermediate result can therefore be inspected and compared between runs, and a single step can be rerun without repeating the earlier ones.

The panel and the trait scores were built in two separate phases. Steps 1 to 9 need no trait information and run by default. Steps 10 to 13 are run on request for each trait and hand over to each other through checkpoint directories that are never overwritten. A trait can thus be added without rerunning the prioritisation, and each trait's scores remain tied to the ranking they were built from.

All operations on genotype files were delegated to PLINK 2, an established and widely tested program, rather than reimplemented. The parts specific to this study, such as clumping in order of biological rank, were written in Python on top of PLINK's output.

The analysis settings are kept in the code itself. Thresholds, weights and domain definitions are named constants in the configuration module. File locations, the PLINK 2 executable and the LD parameters can be changed through environment variables without editing the code, and trait-specific choices are kept in per-trait settings files.

Finally, the follow-up analyses are kept apart from the pipeline. The benchmark module, the perceived-age comparison and the analysis scripts read the finished results and write to their own folders, so a follow-up analysis cannot change a pipeline result.

The software versions, the reference files, the random seed and the commit used for the reported analyses are listed in Section 6.8.

### Notes for 6.2 (delete before submission)

- **Your answer** is the first sentence of "Architectural decisions", in your words. The next two sentences are my additions: they say when a workflow manager *would* pay off, which answers the obvious examiner question in advance. Keep them or drop them.
- **Correction to the review bullet:** it said "each step reads the previous step's TSV". In fact Steps 2–5 all read the Step 1 output (`--filtered-snps`), Step 6 joins the tables of Steps 2–5, and Step 10 reads the Step 7 table (`--candidates`), not Step 9's. "Structure of the workflow" describes the real structure.
- **Table 6.2** organises the 23 modules by scientific task and points to an appendix inventory ("Appendix Z"), as the ZHAW writing guide suggests. The appendix still has to be written.
- **Module name:** the table names `pgs001897_benchmark`, while the text calls it "the benchmark module", as decided in the 5.7 notes. Remove the name from the table if you'd rather not show it.
- **Figure 6.1 is not drawn yet.** It could be combined with Figure 5.1, the workflow diagram: Figure 5.1 for the data and analysis flow, Figure 6.1 for the software components. I can draw it in Python (PDF/PNG) or as Mermaid/Graphviz source you can edit.
- **Out of date in the code (not changed):** the runner's step labels still say "(2.1) … (2.5)"; its docstring says "skin-aging and longevity"; Step 13's label says "and generate thesis figures", although those come from `scripts/thesis_figures.py`.

## 6.3. Data Flow and Processing Pipeline

Trace data through the system, showing inputs, processing stages, intermediate outputs, and final results. Identify important formats and interfaces.

### Draft

Data pass from step to step as tab-separated tables. Table 6.3 lists, for each step, the module, its main inputs, its main outputs and the columns it adds. Figure 5.1 shows the same flow from the side of the analysis.

*Table 6.3. Inputs, outputs and added columns of each step. The output files of Steps 1 to 9 are in `results/`; those of Steps 10 to 13 are in the trait's run directory.*

| Step | Module                                       | Main inputs                                                                                          | Main outputs                                                                                                                                                      | Columns added                                                                                                                                                 |
| ---- | -------------------------------------------- | ---------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1    | `filter_gwas_catalog`                      | GWAS Catalog association file                                                                        | `01_filtered_gwas_snps.tsv`, one row per SNP; `01_gwas_associations.tsv`, every matching association; `01_multi_snp_associations.tsv`, the multi-SNP ledger | `SNP`, `GENE(S)`, `DOMAIN_TAGS`, `PRIMARY_DOMAIN`, trait, p-value, position, risk allele, study and match reason                                      |
| 2    | `skin_expression`                          | Step 1 genes; HPA tissue table                                                                       | `02_skin_expression_scores.tsv`, one row per gene                                                                                                               | `SKIN_EXPRESSION_SCORE`                                                                                                                                     |
| 3    | `eQTL_pQTL`                                | Step 1 SNPs; GTEx v10 significant pairs; deCODE pQTL files                                           | `03_eqtl_pqtl_evidence.tsv`, one row per SNP                                                                                                                    | `EQTL_SCORE` and `PQTL_SCORE`, with matched tissues or proteins, minimum p-values and lookup status                                                       |
| 4    | `literature_evidence`                      | Step 1 genes; PubMed                                                                                 | `04_literature_evidence.tsv`, one row per gene                                                                                                                  | `PUBMED_HIT_COUNT`, `LITERATURE_SCORE`, lookup status                                                                                                     |
| 5    | `pathway_evidence`                         | Step 1 genes and domains; UniProt; Reactome mapping file                                             | `05_pathway_evidence.tsv`, one row per gene and domain                                                                                                          | `UNIPROT_ID`, matched Reactome pathways, `PATHWAY_SCORE`, lookup status                                                                                   |
| 6    | `snp_priority_score`                       | Tables of Steps 2 to 5                                                                               | `06_snp_priority_score.tsv`                                                                                                                                     | `SNP_PRIORITY_SCORE`, the three gene-level scores, `PRIORITY`, `MAIN_REASON`                                                                            |
| 7    | `domain_ranking`                           | Step 6 table                                                                                         | `07_domain_normalized_ranked_snps.tsv`                                                                                                                          | `DOMAIN_RANK`, `DOMAIN_PERCENTILE`, `DOMAIN_SIZE`                                                                                                       |
| 8    | `ld_clumping`                              | Step 7 table; reference panel                                                                        | `08_domain_ld_clumped_snps.tsv`, with manifest, report and reference-matching audit                                                                             | `LD_REFERENCE_MATCH`, `LD_STATUS`, `LD_INDEX_SNP`, `LD_R2`, `LD_DISTANCE_BP`                                                                        |
| 9    | `final_candidate_panel`                    | Step 8 table and manifest                                                                            | `09_final_candidate_panel.tsv`, the panel; an audit of all SNPs; a report                                                                                       | `FINAL_PANEL_STATUS`, `FINAL_PANEL_REASON`, `FINAL_DOMAIN_RANK`, `FINAL_DOMAIN_SIZE`                                                                  |
| 10   | `gwas_effects`                             | Trait settings; effects of the discovery GWAS; GWAS Catalog; Step 1 association ledger; Step 7 table | `10_effects/verified_effects.tsv`, with coverage and lineage audits                                                                                             | Effect and other allele, signed effect, build and position, discovery p-value, source and verification evidence                                               |
| 11   | `score_eligibility`, `reference_samples` | Step 10 checkpoint; Step 7 table; reference panel; eligibility settings                              | `11_eligibility/eligible_variants.tsv`, sample lists, audits                                                                                                    | Counted allele, effect-size and equal weights, harmonisation, effect-allele frequency in the reference                                                        |
| 12   | `paired_scores`                            | Step 11 checkpoint; optionally the Step 7 and Step 2 tables                                          | `12_raw_scores/individual_scores.tsv`                                                                                                                           | Raw scores per individual under effect-size and equal weights (and biological weighting, if requested); numbers of observed and imputed loci; coverage status |
| 13   | `score_standardization`, `score_figures` | Step 11 and Step 12 checkpoints                                                                      | `13_standardized/individual_scores.tsv`, `sensitivity.tsv`, locus contributions, figures                                                                      | Standardised scores, their difference, ranks and rank changes                                                                                                 |

**Input formats.** The sources and versions of the input data are given in Table 5.1; here only their formats matter. Most inputs are tab-separated text: the GWAS Catalog association file, the HPA tissue table, the Reactome mapping file and the deCODE pQTL files, which are compressed and hold one protein each. The GTEx v10 significant pairs are the exception. They are distributed as Parquet files, which pandas reads through the `pyarrow` library, and this is the only reason the package depends on it. PubMed and UniProt are queried over the web, through NCBI E-utilities and the UniProt REST interface. The reference genotypes are a PLINK 2 fileset (`.pgen`, `.pvar`, `.psam`), and the published scores are the harmonised GRCh38 scoring files of the PGS Catalog. The inputs for each trait were prepared by hand: a settings file in JSON that identifies the discovery GWAS and records how its effects were verified, and a tab-separated extract of its effects (Section 5.2).

**Interfaces between steps.** The rsID in the `SNP` column links the variant-level tables. Steps 2, 4 and 5 score genes rather than variants, so Step 6 attaches their scores to each SNP through the genes named in its `GENE(S)` field and takes the highest score where several genes are named (Section 5.4). The pathway score is looked up within the SNP's primary domain. From Step 3 on, each variant-level table keeps all the columns of the one before and adds its own, and Steps 6 to 8 keep every SNP. The table of Step 8 therefore holds the complete record of how each candidate was scored, ranked and clumped, and Step 9 adds the panel decision to it. All tables are read with every column as text, and each step converts only the values it uses into numbers. Identifiers, alleles and p-values are thus carried through unchanged from the source.

**Checkpoints.** Steps 10 to 13 hand over whole directories rather than single files, because each step produces several related files: weights, sample lists, audits and a manifest. The runner passes each directory to the next step, and a step can also be started from an existing checkpoint with a command-line option. Each step first writes into a temporary directory and gives it its final name only once every file is complete. It refuses to write into a directory that already exists. A checkpoint is therefore either complete or absent, and it is never overwritten.

**Manifests.** Step 8 and Steps 10 to 13 each write a manifest alongside their output: a JSON file that records the parameters, the PLINK 2 version and commands where PLINK 2 is used, and SHA-256 checksums of the files read and written. Step 9 records the checksum of its input in its report. The manifests are also part of the interface. Before a step uses the output of an earlier one, it recomputes the checksums and compares them with the manifest, and it stops if a file has changed. Step 9 checks the Step 8 table in this way, Step 11 checks that it is reading the same Step 7 table that Step 10 used, and Steps 12 and 13 check each file they read from a checkpoint against that checkpoint's manifest. Steps 11 to 13 also check that the reference genotypes did not change while they were running, and the benchmark module checks that it uses the same reference genotypes as Step 11. The follow-up analyses also write manifests; those of the analysis scripts record the versions of the Python packages and, where a bootstrap is used, the random seed.

**Local cache.** The answers of the web services are stored in a local cache directory as JSON: the PubMed hit count for each query and the UniProt accession for each gene. A repeated run reads them from there instead of querying again, so it gives the same evidence scores even if the online databases have changed in the meantime. A command-line option bypasses the cache and queries the services anew. The UCSC chain file used to convert the positions of the perceived-age summary statistics from GRCh37 to GRCh38 is kept in the same directory.

**Outputs.** Steps 1 to 9 write to the results directory, and their numbered file names (`01_` to `09_`) follow the order of the steps. Each trait has its own run directory under `results/scores/`, with one subfolder for each of Steps 10 to 13 and one for the benchmark against the published score. The follow-up analyses write to separate folders: the benchmark summary with its confidence intervals and figures, the sensitivity analysis, the top-k comparison, the regional decomposition and the perceived-age comparison. The results reported in this thesis are kept under version control. Large intermediate files, such as the PLINK 2 output of Step 8 and the variant audits of the benchmarks, are not.

### Notes for 6.3 (delete before submission)

- **Checked against the code and `results/`:** file names (`pipeline/config.py`), column headers of every `01_`–`09_` table and of the il6 run directory, tables read as text (`read_snp_table`, `dtype=str`), the highest gene score taken in Step 6, the staging-then-rename of Steps 10–13, and the manifest checks (`final_candidate_panel._read_ld_manifest`, `step7_sha256` in `score_eligibility`, "Reference files changed during Step 11/12/13").
- **Correction to the review bullets:** they implied only Step 13 checks the reference genotypes. Steps 11, 12 and 13 all do, and the benchmark module compares its reference with the Step 11 manifest. The draft says so.
- **Step 12 columns:** `biological_raw` (and `biological_z` in Step 13) are only filled when `--biological-evidence` is given; the table says "if requested".
- **Not mentioned:** `results/corrected_qtl_evidence/`, which documents the rerun after the eQTL/pQTL correction of 6 Dec. It belongs in the corrections appendix rather than here; tell me if you want a sentence.
- **Figure 5.1** is referred to but not drawn yet.

## 6.4. Detailed Algorithm and Component Design

Explain the internal logic of your main components and any new algorithms. Use pseudocode, equations, or diagrams where they clarify your contribution.

### Draft

This section describes the internal logic of the main components. The parameter values and their justification are given in Chapter 5 and are not repeated here. Three components are the main methodological contributions of this thesis and are given as pseudocode: the domain-specific selection of candidate SNPs (Algorithm 6.1), the biology-first LD clumping (Algorithm 6.2) and the paired scoring that compares the three weighting methods (Algorithm 6.3). The other components follow established practice or apply a simple rule, and are described in prose.

**Origin of the components.** The workflow extends an earlier SNP-prioritisation workflow (Pfister, 2026), which was imported into the project repository at the start of the thesis. Table 6.4 shows which components were adapted from it and which were developed for this thesis.

*Table 6.4. Components adapted from the earlier workflow and components developed for this thesis.*

| Component                                                                    | Steps  | Origin  | Changes made for this thesis                                                                                                                                                                                                               |
| ---------------------------------------------------------------------------- | ------ | ------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Domain definitions, gene-and-trait matching, deduplication by lowest p-value | 1      | Adapted | Keywords matched as whole words or phrases; multi-SNP records excluded from selection and kept in a separate ledger; every matched association recorded in a ledger with a content-derived identifier and the checksum of the Catalog file |
| Evidence layers                                                              | 2–5   | Adapted | Reactome pathways defined per domain; eQTLs taken from all significant GTEx variant–gene pairs instead of lead variants; pQTL support restricted to genome-wide significance; 33 instead of 11 deCODE protein files                       |
| Priority score                                                               | 6      | Adapted | Weights unchanged; the global ranking was replaced by the within-domain ranking of Step 7                                                                                                                                                  |
| Within-domain ranking                                                        | 7      | New     | –                                                                                                                                                                                                                                         |
| Biology-first LD clumping                                                    | 8      | New     | –                                                                                                                                                                                                                                         |
| Panel assembly and consistency checks                                        | 9      | New     | –                                                                                                                                                                                                                                         |
| Effect curation, eligibility, paired scoring, standardisation                | 10–13 | New     | –                                                                                                                                                                                                                                         |
| Benchmarking, perceived-age comparison, analysis scripts                     | –     | New     | –                                                                                                                                                                                                                                         |

The corrections to Steps 1, 3 and 5, and their effect on the results, are listed in Appendix X.

**Domain-specific candidate selection (Step 1).** The domain-specific selection combines the gene-and-trait rule with the within-domain ranking of Step 7: a candidate is assigned to a domain by its GWAS association, and it competes only with the other candidates of that domain. Algorithm 6.1 shows the selection.

*Algorithm 6.1. Domain-specific candidate selection (Step 1).*

```text
Input:  GWAS Catalog association file F
        for each domain d: gene list G_d and keyword list K_d
Output: candidate table (one row per SNP), association ledger, multi-SNP ledger

 1  h ← SHA-256 checksum of F
 2  for each chunk of 200,000 records of F:
 3      for each record a and each domain d:
 4          if a gene of G_d occurs as a whole word in the mapped or reported gene field of a
 5             and a keyword of K_d occurs as a whole word or phrase in the trait of a:
 6              add d to the matched domains of a
 7      for each record a with at least one matched domain:
 8          add a to the association ledger, identified by h, its record number and its content
 9          if a reports a haplotype or an SNP–SNP interaction:
10              add a to the multi-SNP ledger; continue with the next record
11          for each rsID s listed in a: add (s, a) to the candidate associations
12  stop with an error if F changed while it was read
13  for each SNP s among the candidate associations:
14      keep the association of s with the lowest p-value
15          (invalid or missing p-values rank last; remaining ties are broken by fixed record fields)
16      primary domain of s ← the domain matched by the kept association
17      domain tags of s ← all domains matched by any association of s
```

Reading the Catalog in chunks keeps memory use independent of the size of the file. Because every SNP keeps one association, all later steps operate on exactly one row per SNP. In the reported analysis, every association matched exactly one domain, so the primary domain of each SNP was determined by its kept association alone (Section 5.3).

**Priority score and within-domain ranking (Steps 6 and 7).** Step 6 attaches the gene-level scores to each SNP through the genes in its gene field, taking the highest score where several genes are named, and computes the weighted sum given in Section 5.4. Step 7 ranks the candidates of each domain by this score with competition ranking, so that tied scores share a rank, and converts each rank into a percentile. Both steps add columns and remove no candidate.

**Biology-first LD clumping (Step 8).** Standard clumping, as implemented in PLINK's `--clump` (Chang et al., 2015), takes SNPs in order of their association p-value and keeps the most significant SNP of each correlated group. Here the order is set by the biological evidence instead, so that each locus is represented in the panel by its best-supported SNP. PLINK 2 computes only the pairwise r²; the selection itself was implemented in Python (Algorithm 6.2).

*Algorithm 6.2. Biology-first LD clumping within domains (Step 8).*

```text
Input:  ranked candidates C (Step 7), reference panel R, threshold t, window w
Output: LD status of every candidate; index SNP, r² and distance for clumped candidates

 1  for each candidate c in C:
 2      if c has no record in R:             status(c) ← missing_reference
 3      else if c has several records in R:  status(c) ← ambiguous_reference
 4      else if c is monomorphic or uncalled among the founders:
 5                                           status(c) ← unevaluable_reference
 6  E ← all pairs of remaining candidates in the same domain and within w of each other
 7  compute r² for every pair in E with PLINK 2 (unphased genotype correlation)
 8  stop with an error if r² is missing or undefined for any pair in E
 9  for each domain d:
10      order the remaining candidates of d by domain rank, then GWAS p-value, then rsID
11      kept ← empty list
12      for each candidate c in this order:
13          if some k in kept has r²(c, k) ≥ t and distance(c, k) ≤ w:
14              status(c) ← clumped; index(c) ← the first such k
15          else:
16              status(c) ← retained; append c to kept
```

The algorithm differs from standard clumping in three ways. First, the order of selection is biological rank, and the GWAS p-value only breaks ties. Second, candidates are compared only within their domain, so that each domain panel is complete in itself. Third, a missing r² value stops the run instead of being read as independence (line 8), and candidates whose LD cannot be evaluated receive their own status rather than being dropped (lines 1–5). As in standard clumping, a clumped SNP never becomes the index of another.

**Panel assembly (Step 9).** Step 9 keeps the retained candidates as the panel and renumbers them within each domain. Before writing the panel, it checks that the Step 8 table is consistent. For example, every clumped SNP must name an index SNP that is retained, lies in the same domain and comes earlier in the biological order, and every r² and distance must lie within the clumping parameters. Any violation stops the run.

**Allele harmonisation and eligibility (Steps 10 and 11).** The effect curation and the eligibility checks follow standard practice for polygenic scores (Choi et al., 2020; Marees et al., 2018). Variants are matched to the reference panel by GRCh38 position and allele pair, strand flips are resolved by complementing the alleles, and palindromic variants are excluded unless documented evidence resolves their strand. Sample and variant call-rate filters are applied, and the eligible variants of each trait are clumped again within each domain. This second clumping uses the same rule as Algorithm 6.2, ordered by biological rank and then discovery p-value; its r² is computed from the reference dosages. The criteria are given in Section 5.3.

**Paired scoring (Step 12).** The comparison of the three weighting methods relies on scores that differ only in their weights. Step 12 therefore computes all three from the same variants, the same samples and the same genotype dosages, in a single PLINK 2 run per model, where a model is one trait and one domain (Algorithm 6.3). For individual i, the raw score under weighting method m is

  S_i^m = Σ_j w_j^m × G_ij,

where G_ij is the dosage of the counted (effect) allele of variant j, and w_j^m is the GWAS effect β_j, its sign, or β_j × (1 + 0.10 × k_j) for the biological weighting (Section 5.4).

*Algorithm 6.3. Paired scoring of the three weighting methods (Step 12).*

```text
Input:  Step 11 checkpoint (models, eligible variants with counted allele and β, samples,
        reference allele frequencies); optionally the Step 7 table for biological weighting
Output: raw scores per individual and model; checkpoint with manifest

 1  verify every checkpoint file against the Step 11 manifest
 2  extract the eligible variants and the samples from the reference panel once (PLINK 2)
 3  for each model with at least one eligible variant:
 4      for each variant j:
 5          w_GWAS(j)  ← β_j
 6          w_equal(j) ← sign(β_j)
 7          if biological weighting is requested:
 8              k_j ← number of supported layers among eQTL, pQTL and skin expression
 9              w_bio(j) ← β_j × (1 + 0.10 × k_j)
10      compute all weighted dosage sums in one PLINK 2 --score run,
            replacing a missing dosage by twice the reference allele frequency
11      stop with an error if PLINK used other variants or samples than the model's
12      for each sample: record the raw scores and the numbers of observed and imputed loci
13  stop with an error if the reference files changed during the run
14  publish the checkpoint and its manifest
```

Because the three scores of a model share every input except the weights, their differences can be attributed to the weighting alone. Step 13 standardises each score in the reference sample and computes the differences and rank changes between methods.

**Benchmark matching.** The benchmark module computes each published score in the same samples. Its matching rules are given in Section 5.3; the implementation adds two details. A registry in the module records, for each published score, its trait, domain, declared weight type, matching mode and whether its direction must be reversed, and the scoring file's header must agree with this entry. The three largest scores are matched one chromosome at a time, and the partial sums are added, which limits memory use.

**Bootstrap confidence intervals.** The confidence intervals for the agreement statistics were computed with a standard paired percentile bootstrap over individuals (Efron & Tibshirani, 1993), with the settings given in Section 5.8. Within one comparison, every resample uses the same individuals for all versions of the domain score, so that differences between methods are paired. Each comparison starts its own random-number generator from the same fixed seed, so an interval does not depend on which other comparisons were run in the same call. An automated test checks this property.

### Notes for 6.4 (delete before submission)

- **Origin of the components (Table 6.4):** taken from git history.
  - The repository starts on 28 Sep 2026 with the earlier workflow, first added as a submodule (`SNP-Prioritization-Pipeline`), then flattened into the repository root (`8c4e55c`).
  - That import already had Steps 1–6: the eight domains, the gene-and-trait rule, chunked reading of the Catalog, deduplication by lowest p-value, the five evidence layers and the same priority-score weights.
  - Step 7 was added on 30 Sep (`a954ae8`), Step 8 on 1 Oct (`7739b1c`), Step 9 on 5 Oct, and Steps 10–13 from 29 Nov.
  - Please check the table against what you know of the earlier workflow.
- **Conflict with your answer:** you named "domain-specific SNP selection" as a main contribution of this thesis. In git, however, the gene-and-trait rule itself comes from the earlier workflow. The draft therefore frames the contribution as the inherited rule combined with the within-domain ranking (new) and the revised matching (whole-word keywords, multi-SNP ledger). If you mean something else by "domain-specific SNP selection", tell me and I'll rewrite that paragraph and Table 6.4.
- **Domain-order tie-break:** left out of Algorithm 6.1 and the text, as you asked. Line 16 says "the domain matched by the kept association", which is exact for the reported run. The code is unchanged (`_domain_key` in `filter_gwas_catalog.py`). Section 5.3 still mentions the domain order in one sentence. Tell me if you want it removed there too.
- **Citations to check:** Choi et al. (2020), the PRS tutorial in *Nature Protocols*, and Efron & Tibshirani (1993) are new; Chang et al. (2015) and Marees et al. (2018) are already cited in chapter 5.
- **Bootstrap test:** `test_intervals_do_not_depend_on_other_comparisons` in `tests/test_thesis_figures.py`.
- **Algorithm captions** are placed above the pseudocode, like table captions. Change this if your supervisor treats algorithms as figures (caption below).

## 6.5. Implementation and Technology Choices

Describe the programming languages, libraries, frameworks, and storage solutions used. Explain choices that materially affect the system.

### Draft

The workflow was written in Python and requires version 3.10 or later. The reported results were produced with Python 3.13.7, and the automated tests run on Python 3.10, 3.11 and 3.12 (Section 6.7). Table 6.5 lists the libraries and external tools and what each is used for.

*Table 6.5. Libraries and external tools.*

| Component    | Version                      | Use                                                                                                                |
| ------------ | ---------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| pandas       | ≥ 2.0, < 3.0                | Reading, joining and writing all tables                                                                            |
| NumPy        | ≥ 1.23, < 3.0               | Bootstrap resampling and array computations in the follow-up analyses                                              |
| pyarrow      | ≥ 14.0                      | Reading the GTEx v10 Parquet files through pandas                                                                  |
| requests     | ≥ 2.31, < 3.0               | Queries to NCBI E-utilities (PubMed) and the UniProt REST interface                                                |
| matplotlib   | ≥ 3.6, < 4.0                | Score and summary figures                                                                                          |
| PLINK 2      | v2.0.0-a.7.10 (29 Sep 2026)  | All operations on genotype files: subsetting, allele frequencies, LD and weighted dosage sums (Chang et al., 2015) |
| pytest, ruff | ≥ 8.0, < 9.0; ≥ 0.6, < 1.0 | Automated tests and code style checks (development only)                                                           |

PLINK 2 is an external program and is not installed with the Python package. The workflow finds it on the system path, or through an environment variable that names the executable, and records its version in every manifest of a step that calls it (Section 6.3). Before it computes LD, the clumping step also checks that the installed version supports the options it needs.

**Choice of tools.** The analysis combines a general-purpose table library with an established command-line genetics tool rather than a specialised genomics framework such as Hail or an R package such as bigsnpr. The data processed in Python are small: a few hundred candidate SNPs, a few dozen variants per score and 525 samples. pandas handles them on a single computer without a cluster, a distributed engine or a second programming language. The genotype computations, where size and correctness matter most, were left to PLINK 2, which is widely used for LD estimation and polygenic scoring. Two further libraries are confined to one task each: pyarrow is needed only because GTEx distributes its v10 significant pairs as Parquet, and requests only for the two web services.

**Dependency versions.** The Python dependencies are specified as bounded version ranges, for example pandas ≥ 2.0 and < 3.0, in both the package metadata and the requirements file (Section 5.9). The lower bound of each range is the oldest version the code is meant to run with; the upper bound excludes the next major version, which may change behaviour. No lock file of exact versions was kept. Two installations made at different times can therefore receive different versions within these ranges, which is a limitation for exact reproducibility. To reduce it, the manifests of the analysis scripts record the versions of pandas, NumPy and matplotlib that produced each result (Section 6.3), and the PLINK 2 version is recorded wherever PLINK 2 is used.

**Storage.** All data are stored as flat files and no database is used: tab-separated tables, some of them compressed, JSON manifests and settings, and PLINK 2 filesets. Flat files can be opened with any text editor or spreadsheet program, compared line by line between runs and kept under version control. The large raw inputs are not part of the repository, either because of their size or because of the terms under which they are distributed: the GWAS Catalog, HPA, GTEx, deCODE and Reactome files, the reference genotypes, the published scoring files and the perceived-age summary statistics. Their sources and versions are listed in Table 5.1.

**Implementation choices that affect results.** Four lower-level choices can change results and were therefore made deliberately:

- *Tables are read as text.* pandas would otherwise convert values on reading: it would treat strings such as "NA" as missing, and convert numbers to floating point, which can change how they are written out again. Reading every column as text and converting only the values a step uses keeps identifiers, alleles and p-values exactly as in the source (Section 6.3).
- *p-values are compared as decimal numbers.* GWAS Catalog p-values can be smaller than the smallest number a standard floating-point value can hold (about 10⁻³⁰⁸), and would then all become zero and tie. Where p-values decide an order, in the deduplication of Step 1 and the tie-breaks of the clumping steps, they are parsed as exact decimal numbers instead.
- *Files are hashed as streams.* Checksums are computed over blocks of 8 MB, so that even the largest input files can be hashed without being loaded into memory.
- *LD is computed by PLINK 2.* The r² values come from PLINK 2 rather than from a reimplementation in Python, and the Python code only decides which SNPs to keep (Section 6.4).

### Notes for 6.5 (delete before submission)

- **NumPy added as an explicit dependency** (`numpy>=1.23,<3.0`) in [requirements.txt](../requirements.txt) and [pyproject.toml](../pyproject.toml), next to pandas. It is imported directly in four analysis scripts and `pipeline/perceived_age_comparison.py`, but was previously installed only as a pandas dependency. The environment has NumPy 2.5.5. All 433 tests pass and ruff reports no issues. The lower bound 1.23 matches what pandas 2.x supports. It has not been tested itself, since CI installs the newest NumPy available for each Python version.
- **Consistent with Section 5.9:** same wording ("version ranges, for example pandas ≥ 2.0 and < 3.0; no lock file"). The missing lock file is described here as a reproducibility limitation. It should also appear in the limitations of the Discussion.
- **QUESTION (still open), why pandas plus PLINK 2:** the paragraph "Choice of tools" is my wording, based on the data sizes and on PLINK 2 being standard. Please check it reflects your actual reasons, or replace it with one sentence of your own.
- **PLINK version:** "PLINK v2.0.0-a.7.10 M1 (29 Sep 2026)" in the Step 10–13 manifests. "M1" is the Apple Silicon build; the draft leaves it out.

## 6.6. User Interface and Configuration

Explain how a user runs and configures the system, whether through a command line, configuration file, notebook, or graphical interface.

### Draft

The system is operated entirely from the command line; it has no graphical interface and no notebooks. A user runs the workflow through the runner, runs the benchmarks and follow-up analyses as separate commands, and configures it on three levels: the configuration module, environment variables and per-trait settings files.

**Running the workflow.** The runner, `run_pipeline.py`, executes the steps in order. Without options it runs Steps 1 to 9 for all eight domains and writes the domain candidate panel. The most important options are:

- `--start-from` and `--stop-after`, which select the first and last step to run (1 to 13);
- `--domains`, which restricts Step 1 to some of the eight domains;
- `--no-cache`, which bypasses the local cache and queries PubMed and UniProt anew.

Steps 10 to 13 are run for one trait at a time and need further options: the trait's settings file (`--score-config`), an optional file of reference and quality-control settings (`--eligibility-config`), and a new output directory for each step. The option `--biological-evidence` adds the biologically weighted score. A later run can start from an existing checkpoint with `--effects-input`, `--eligibility-input` or `--scores-input`, so that Steps 12 and 13, for example, can be repeated without repeating the effect curation. The following command computes the skin-colour scores and benchmarks them against the published score PGS001897:

```bash
run=results/scores/skin_colour_example
python run_pipeline.py --start-from 10 --stop-after 13 \
  --score-config data/skin_colour_benchmark/gcat_skin_colour_settings.json \
  --effects-output "$run/10_effects" \
  --eligibility-config data/skin_colour_benchmark/gcat_skin_colour_eligibility.json \
  --eligibility-output "$run/11_eligibility" \
  --scores-output "$run/12_raw_scores" \
  --standardization-output "$run/13_standardized" \
  --pgs001897-output "$run/pgs001897"
```

**Benchmarks and follow-up analyses.** The published scores can be computed in two ways. For the two pigmentation scores, the runner offers an option that runs the benchmark directly after Step 13, as in the example above. All nine published scores, including these two, can also be computed with the benchmark module as a separate command, which takes the identifier of the published score and an existing Step 13 checkpoint; a different scoring file can be given if needed. The runner options are thus a shortcut for the most frequently repeated case. The same module rebuilds the summary table of all benchmarks. The perceived-age comparison is a separate command that takes the summary statistics, the chain file for the coordinate conversion, the reference panel and an output directory. The four analysis scripts are run with Python directly. Their options set the input and output folders and, where applicable, the number of bootstrap replicates, the random seed, the biological increments of the sensitivity analysis or the window of the regional decomposition.

**Configuration.** Table 6.6 shows where each kind of setting is kept.

*Table 6.6. Configuration levels.*

| Level                                         | Settings                                                                                                                                                                                                                              | How they are changed                           |
| --------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------- |
| Configuration module (`pipeline/config.py`) | Domain gene and keyword lists, evidence tiers and thresholds, priority-score weights, Reactome pathways per domain, default file paths                                                                                                | Editing the module                             |
| Environment variables                         | Data, results and cache directories; individual input and output files; the PLINK 2 executable; the reference panel; the LD threshold and window; an NCBI API key, which raises the PubMed request rate from about 3 to 10 per second | Setting the variable before a run              |
| Per-trait settings files (JSON)               | Discovery GWAS, analysis identifier, genome build, effect type and source checksum, and the verification evidence for the effects; reference panel and allele-harmonisation evidence for Step 11                                      | One file per trait, passed on the command line |

The configuration module holds the scientific choices of the workflow, so that each threshold and weight is defined once and can be found in one place (Section 6.1). The environment variables let the workflow run with data and tools in other locations without any change to the code. The settings files keep everything that differs between traits outside the code, so that a trait can be added by writing a new settings file and effect extract.

**Protection against overwriting.** Steps 10 to 13 and the benchmark refuse to write into an output directory that already exists, so a previous result cannot be lost by repeating a command. The analysis scripts replace an existing output folder only when they are called with `--replace`. Even then, they refuse to replace a folder that was not written by the same script, which they recognise from its manifest.

**Setup.** A Makefile provides short commands for the routine tasks: creating a virtual environment, installing the dependencies with or without the development tools, running the tests and the style check, running Steps 1 to 9 and removing temporary files.

**Limitations.** Apart from the paths, the PLINK 2 executable and the LD parameters, the analysis settings can be changed only by editing the configuration module. This keeps all scientific choices in one reviewed file, but it means that an alternative setting, such as other priority-score weights, cannot be tried from the command line and is not recorded in a manifest separately from the code version.

### Notes for 6.6 (delete before submission)

- **Checked against the code:** the runner options (`run_pipeline.py --help`), the benchmark command (`--standardized-input`, `--output`, `--score-id`, `--score-file`, `--summary-root`), the perceived-age command (`--summary`, `--chain`, `--reference-prefix`, `--output`, all required), the script options, the Makefile targets and the environment variables in `pipeline/config.py`.
- **Two benchmark routes (review flag):** the runner options for two scores are now presented as a shortcut, and the standalone command as the general route.
- **The example** is the skin-colour command from the README, unchanged.
- **New detail, worth checking:** the analysis scripts refuse to replace a folder they did not write (`scripts/thesis_figures.py`, line 411: "was not written by this script; refusing to replace it").
- **Limitation, last sentence:** settings changed in `config.py` are recorded only through the code version (commit). Steps 8 and 11–13 do record their own LD and eligibility parameters in their manifests, but Steps 1–7 do not record the domain lists or weights.
- **Module name:** the text says "the benchmark module" and does not give the file name `pgs001897_benchmark`, as agreed for chapter 5. Its command line is in the README.

## 6.7. Software Testing and Verification

Describe how you check that the implementation behaves correctly, including component tests, integration tests, input validation, and handling of edge cases.

### Draft

The implementation was checked in three ways: by automated tests on small, constructed inputs; by validation checks in the code itself, which run on the real data at every execution; and by comparing the results before and after each correction.

**Automated tests.** The code is covered by 433 automated tests, written with pytest, in 21 test files, mostly one per module. The test inputs are small and either sampled from the real resources (a GWAS Catalog extract, a Human Protein Atlas extract and a Reactome subset) or synthetic, built inside the test so that the expected result is known exactly. Table 6.7 groups the tests by what they check.

*Table 6.7. Kinds of automated tests.*

| Kind | What is checked | Example |
|---|---|---|
| Unit tests | Parsing, evidence tiers, ranking, weights and statistics of individual functions | Keywords match whole words only; tied priority scores share a rank |
| Edge cases | Inputs that are incomplete, malformed or ambiguous | Missing columns, invalid p-values, multi-SNP records, palindromic alleles, monomorphic variants |
| Integration tests | Steps 10 to 13 run in sequence on a synthetic reference panel of a few samples, which is converted to PLINK 2 format inside the test; hand-over between checkpoints | A checkpoint that was changed after it was written is rejected |
| Runner tests | The runner calls the right steps in the right order and passes on its options | By default the run stops after Step 9 |
| Web services | PubMed and UniProt are replaced by stand-ins that return fixed answers | A cached answer is used without a new request |
| Determinism and regression | Repeated runs give identical results; corrected errors do not return | The clumping result does not depend on the order of the LD pairs; each bootstrap interval is independent of the other comparisons |

The tests that call PLINK 2 are skipped when it is not installed: 21 of the 433. All 433 pass on the computer that produced the results.

**Continuous integration.** The tests and a style check (ruff) run automatically on every change submitted to the main branch, on Python 3.10, 3.11 and 3.12. The real databases are not downloaded for these runs, because of their size and their terms of use, and PLINK 2 is not installed, so the 21 PLINK 2 tests are skipped there. The reported results were produced with Python 3.13.7, which is not part of the automated runs; the full test suite was run with it locally.

**Validation in the code.** The tests check the code on constructed inputs; the validation checks protect the real analysis. Each step checks its inputs before it uses them and stops with an error message instead of continuing with doubtful data (Section 6.1). The main checks are:

- required columns must be present, identifiers must be unique and values must be in their valid range;
- the genome build of each effect source must be declared as GRCh37 or GRCh38;
- every file read from an earlier step must match the checksum in that step's manifest (Section 6.3), and the reference genotypes must not change during a run;
- the output of PLINK 2 must contain exactly the variants and samples that were passed to it;
- the clumping result must be internally consistent before the panel is assembled (Section 6.4).

Where a value is unusable but should not stop the run, it is kept and marked rather than removed. Invalid or missing GWAS p-values, for example, are ranked after all valid ones, and variants or samples excluded by a step are listed with their reason in an audit table.

**Verification of the results.** Errors found during development were corrected in the code, a test was added for each, and all affected steps were rerun. For each correction, the numbers of candidates and panel SNPs before and after were recorded (Appendix X). Several checks were also built into the analyses themselves:

- the sensitivity analysis confirmed that a biological increment of 0 reproduces the GWAS-weighted score (Section 5.5);
- for every benchmark, the checksum of the published scoring file and the number of its variants that were used and excluded, by reason, are recorded in the manifest;
- the perceived-age comparison recomputes its agreement from the saved scores and checks that it matches.

**Limitations.** Test coverage, the share of the code executed by the tests, was not measured. The automated runs do not include Python 3.13, which produced the reported results, and do not exercise PLINK 2; these parts were tested only locally.

### Notes for 6.7 (delete before submission)

- **Checked by running the tests:** 433 passed locally (PLINK 2 installed). With PLINK 2 hidden from the path, 412 passed and 21 were skipped (20 through `make_reference` in `tests/test_score_eligibility.py`, which the Step 10–13 integration tests share, and 1 in `tests/test_ld_clumping.py`). The last CI run on `main` (PR #11 merge) passed.
- **Correction to the review bullet:** `tests/test_scoring_pipeline.py` does not run Steps 10–13 end to end; it checks the runner's wiring, with the step functions replaced by stand-ins. The end-to-end runs on a synthetic reference are in `test_paired_scores.py`, `test_score_standardization.py` and `test_pgs001897_benchmark.py`, and use PLINK 2. The table says so.
- **"A test was added for each" correction:** please confirm. The corrections in `docs/corrections.md` each came with test changes in the same commits as far as I can see, but I have not checked every one.
- **Review flags, not changed in code:**
  - Python 3.13 is not in the CI matrix. The draft states the mismatch. Adding `"3.13"` to `.github/workflows/ci.yml` would remove it; tell me if you want that.
  - No coverage measurement. The draft states it as a limitation. Measuring it would need `pytest-cov`.
  - The test file `test_pgs001897_benchmark.py` has the same misleading name as its module. The text doesn't name test files, so it doesn't matter here.
- **Biological increment 0:** the draft relies on chapter 5 (Section 5.5) for "checked as part of the sensitivity analysis". `tests/test_biological_sensitivity.py::test_rerun_must_reproduce_benchmark_input` is the corresponding test.

## 6.8. Packaging, Documentation, and Reproducible Execution

Explain installation, dependency management, environment setup, versioning, and user documentation. Describe how another researcher can execute the workflow consistently.

### Draft

The workflow is distributed as a Git repository that contains the code, the tests, the documentation, the per-trait settings and the results reported in this thesis. It is not installed as a package: a user works in a copy of the repository and runs every command from its top-level folder.

**Installation.** The repository is cloned, and a virtual environment is created with Python 3.10 or later. The Python dependencies are then installed from the requirements file, which contains the version ranges listed in Table 6.5. A second requirements file adds the test and style-check tools. The Makefile combines these steps into a single command (Section 6.6). The package metadata in `pyproject.toml` record the name, the version, the required Python version, the licence and the same dependency ranges. PLINK 2 is not a Python package and was installed separately. The workflow finds it on the system path or through an environment variable, and its version can be checked with `plink2 --version`.

**Data setup.** The raw inputs are not part of the repository (Section 5.9.1). A user downloads them from the sources given in the README and places them in the data folder under the expected file names. Inputs kept elsewhere can be named through environment variables instead (Section 6.6). The reference panel is built from three files from the PLINK 2 resources page by a shell script in the repository. The script selects the 633 European individuals, checks the sample identifiers and populations, and writes the PLINK 2 fileset together with counts and validation reports. The SHA-256 checksums of the prepared files are kept in the repository, so a rebuilt panel can be compared with the one used here. No checksums of the original downloads were available, so a rebuilt panel can be shown to match the prepared files, but not to come from the same upstream release (Section 5.2). The per-trait settings and the curated effect extracts are included in the repository. The published scoring files are downloaded from the PGS Catalog into a separate folder.

**Documentation.** The documentation is kept in the repository as Markdown files next to the code (Table 6.8).

*Table 6.8. User documentation in the repository.*

| Document | Content |
|---|---|
| README | Repository layout, requirements, installation, input data and their sources, the commands for every step and analysis, tests, and a summary of the main results |
| Method notes (`docs/`) | Biological prioritisation and ranking, LD clumping, panel assembly, benchmark confidence intervals, and the correction log |
| Benchmark guides (`data/`) | One per group of domains: the discovery GWAS of each trait, how its effects were extracted and checked, and the commands for its scores and benchmark |
| Reference panel guide | Origin of the genotype files, how the panel was prepared, and how to rebuild it |
| Module docstrings and `--help` | Purpose, inputs, outputs and options of each step and script |

The README is the entry point and links to the other documents. The method notes explain the reasons for the main design decisions in more detail than the code comments. The correction log lists every change that altered the results of Steps 1 to 9 (Section 6.7).

**Versioning.** Git tracked changes to the source code throughout development, and the repository was hosted on GitHub. The automated tests ran on every change submitted to the main branch (Section 6.7). The package carries the version number 1.0.0. The results are stored in the repository together with the code, so the code version that produced each result can be identified from the Git history. The correction log documents the methodological changes and their effects on the results, with references to the corresponding Git commits. The version used for this thesis is identified in Section 5.9.1.

**Reproducing the results.** Another researcher reproduces the results in the following order:

1. Install the environment and PLINK 2, obtain the raw inputs and build the reference panel.
2. Run Steps 1 to 9 with the runner, without options.
3. For each of the nine traits, run Steps 10 to 13 and the benchmark against the published score with the commands in that trait's benchmark guide, then rebuild the benchmark summary.
4. Run the analysis scripts for the confidence intervals and figures, the sensitivity analysis, the comparison with single SNPs and the regional decomposition, and run the perceived-age comparison.

Whether a rerun reproduced the reported results can be checked without comparing every table by hand. The SHA-256 hashes in the manifests identify each input and output file, so a rerun matches the reported one when its hashes are the same (Section 6.3). The manifests also record local file paths, which differ between computers; the hashes, not the paths, identify the files. All random resampling uses a fixed seed (Section 5.8), so the bootstrap intervals are reproduced exactly. Steps 4 and 5 query PubMed and UniProt at the time of the run, and the databases read by Steps 1 to 5 are updated regularly. A complete rerun at a later date can therefore give different evidence and a different ranking. To reproduce the reported panel exactly, Steps 6 to 9 can be rerun from the evidence tables stored in the repository, and the runner offers this through its option for the first step (Section 6.6).

**Limitations.** Three properties of the current setup limit how easily and how exactly the results can be reproduced:

- *No single command.* The analysis needs several documented commands. The trait commands are spread across the README and four benchmark guides and must be repeated for each trait. No script runs the whole analysis in one step.
- *Version ranges instead of exact versions.* The Python dependencies are specified as version ranges, and no lock file of exact versions was kept (Section 6.5). An installation made later can receive newer versions within the ranges. The manifests of the analysis scripts record the library versions that produced each result, which shows whether a difference could come from a version change.
- *No captured environment.* No container or environment file captures the operating system, the Python version and PLINK 2 together. PLINK 2 is installed by hand. Its version is recorded in the manifests of the steps that call it, but it is not enforced.

These limitations affect the effort and the exact library versions needed to repeat the analysis. They do not affect the traceability of the reported results: every result is stored with the checksums of its inputs and the parameters that produced it.

### Notes for 6.8 (delete before submission)

- **Your answer:** the current state is described as a limitation. No reproduction script, lock file or container is added. The three limitations at the end of the draft cover the questions and the two "missing" flags from the review bullets.
- **Your wording for versioning** is kept, with one sentence added: the automated tests ran on every change submitted to `main`, as in 6.7. I didn't write "before they were added", because PR #11 was merged while CI was still running. Pull requests #2–#11 were used from October onwards, but you took that out of the bullet, so the draft doesn't mention them.
- **Run times left out:** the review bullet gave about 18 minutes for the sensitivity analysis and about 5 minutes per regional-overlap run. I can't find these numbers in the README, the docs or the manifests, so the draft leaves them out. If you timed the runs, add them to step 4 of the list.
- **Still open, from 5.9.1:** there is no release tag for the thesis version, and the version `1.0.0` isn't tied to a commit. The draft points to Section 5.9.1 for the version used. That section still has the placeholder.
- **Not installable as a package:** [pyproject.toml](../pyproject.toml) has no `[build-system]` section, and the repository has several top-level folders, so `pip install .` is not the intended route. The draft says the workflow is run from the repository and not installed. This matches the README.
- **New point, worth checking:** the draft says a later full rerun of Steps 1 to 5 can give different evidence (PubMed counts grow, and the databases are updated). The `.cache/` folder is not in Git, and the evidence tables in `results/` are. Reproducing from Step 6 is documented in the README (`--start-from 6 --stop-after 7` "from the evidence snapshots").
- **Section 5.2** is cited for the missing upstream checksums of the reference panel. That is where chapter 5 states it (line 88).

## 6.9. Use of AI tools

### Draft

AI tools were used to support the implementation, the documentation and the drafting of parts of this thesis. Table 6.9 lists the tools, the versions and periods recorded, and what each was used for. The analytical decisions, and the responsibility for the code, the results and the text, remained with the author.

*Table 6.9. AI tools used in this thesis.*

| Tool | Model | Period of use | Use |
|---|---|---|---|
| Claude Code (Anthropic) | Claude Opus 5.5 | 6–16 December 2026 | Implementation, tests, reruns of analyses, documentation and drafts of Chapters 5 and 6 |
| GitHub Copilot coding agent | Not recorded | 16 November – 6 December 2026 | Three changes: fixes for the automated tests and style check, and updated test expectations |
| Codex (OpenAI) | Not recorded | [period] | [use] |

The periods are taken from the Git history, which records the AI tool as co-author for each change it contributed to. [Add any use that is not recorded there.]

**Code and analyses.** Claude Code worked in the repository, under the author's instructions. It contributed to 29 of the 61 commits in the main history. Three further commits on 16 December were made the same way without the co-author entry. The work included:

- implementing new analyses and checks, among them the bootstrap intervals, the perceived-age comparison, the sensitivity analysis and the regional decomposition;
- the corrections of Steps 1 and 3 listed in the correction log, and the reruns of the affected steps;
- writing and updating tests;
- documentation: the README, the method notes and the benchmark guides.

The GitHub Copilot coding agent made three small changes that let the automated tests and the style check pass again after earlier changes. [Describe what Codex was used for.]

**Thesis text.** Claude Code was used to draft Chapters 5 and 6 section by section. Each draft was based on the review notes for that section, the author's answers to open questions, the code, the results and the Git history. The author reviewed and revised the drafts, and decided on all content. [State whether AI tools were used for any other chapter, for language editing only, or not at all.]

**Verification.** The output of the AI tools was checked in the same way as code and text written by hand, and some checks were added specifically for it:

- *Code* was run through the automated tests and the style check (Section 6.7), and new analyses received their own tests on small inputs with known results.
- *Results* were checked against the manifests, and every change to the results of Steps 1 to 9 was recorded with its effect in the correction log (Section 6.7).
- *Statements in the text* about the workflow were checked against the code, the results and the Git history. Several statements in the review notes and in the code documentation were found to be wrong in this way and were corrected. For example, one claimed that all three weighting methods always run, although the biological weighting is optional.
- *References* were checked against the original publications. [Confirm.]

**Responsibility.** The scientific decisions were made by the author: the choice of the eight domains and their genes and keywords, the evidence layers, thresholds and weights, the choice of the benchmark traits and published scores, and the interpretation of the results. The AI tools carried out tasks within these decisions and proposed changes, which the author accepted, changed or rejected.

[Declaration as required by the institution: wording, form or appendix, to be added once confirmed.]

### Notes for 6.9 (delete before submission)

- **Sources of the facts:**
  - *Claude:* 29 commits carry the co-author line "Claude Opus 5.5" (6–15 Dec 2026). The three commits of 16 Dec have no co-author line because you asked me not to add it, so the draft mentions them separately. Total: 61 non-merge commits on the current branch. I haven't checked whether Claude Code was used before 6 Dec without a co-author line; add it if so.
  - *Copilot:* the coding agent is co-author of `41bf992` (16 Nov), `6396052` (29 Nov) and `238cb58` (6 Dec). The model isn't recorded.
  - *Codex:* the only trace is one local checkpoint, `refs/codex/...`, written on 16 Dec 2026 at 01:50. It isn't a commit and records no model or task. Fill in the row and the sentence, or remove Codex from the table if you didn't use it for thesis work.
  - *Floriel:* left out, as you asked.
- **Things only you can confirm** (marked with brackets in the draft):
  - whether AI tools were used for other chapters or for language editing;
  - whether references were checked;
  - that you revised the drafts. The sentence "The author reviewed and revised the drafts" should be true as written.
- **Corrections:** the old bullet said errors made by AI tools were documented in `docs/corrections.md`. The log doesn't say who caused each error, and Steps 1–6 come from your earlier workflow, so the draft only says every change was recorded. The example of a wrong statement (Step 12, the three weightings) comes from the runner docstring. Two wrong statements in the review notes were also found and corrected: the runner tests running Steps 10–13 end to end, and every step reading the previous step's table.
- **Your institution's requirements:** still open. The placeholder at the end of the draft holds the declaration. If an appendix is needed, Table 6.9 could move there, and this section could keep a short summary. `Thesis doc/N_AA_Writing_student_assignments.pdf` may contain the ZHAW rules; I haven't read it.
- **Model naming:** "Claude Opus 5.5" is the name recorded in the commits. Claude Code is the tool, and Claude Opus 5.5 is the model.
