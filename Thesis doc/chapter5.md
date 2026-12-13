# 5. Materials and Methods

Explain how the research is conducted and evaluated in enough detail to support reproduction.

> Key for the review bullets below: **Cover** = content to write; **Files** = where the facts live; **FLAG** = outdated, missing or inconsistent; **QUESTION** = a decision whose rationale I could not find in the repository. Delete this block and the bullets once the text is drafted.

## 5.1. Overall Study Design

Describe the full research workflow, from input data to evaluation and biological interpretation. A workflow diagram is useful here.

- **Cover:** frame the study as exploratory and comparative (as in the Master_Thesis_V3 research question), with no predictive validation, because there is no independent phenotyped target sample.
- **Cover:** the workflow in three stages:
  - Selection, Steps 1–9: GWAS Catalog filter → evidence layers (expression, eQTL/pQTL, literature, pathways) → priority score → within-domain ranking → within-domain LD clumping → final panel of 141 SNPs.
  - Scoring, Steps 10–13: verified discovery-GWAS effects → eligibility and harmonisation → paired weighted, equal and biological scores → standardisation.
  - Evaluation: agreement with published PGS, then the follow-up analyses (sensitivity, lead-SNP/top-k, regional overlap, perceived age).
- **Cover:** the eight biological domains, and the fact that two of them (cellular senescence, barrier/epidermal maintenance) end with no panel SNPs.
- **Files:** [run_pipeline.py](../run_pipeline.py), the step tables in [README.md](../README.md), [pipeline/config.py](../pipeline/config.py) (`BIOLOGICAL_DOMAINS`), [docs/final_candidate_panel.md](../docs/final_candidate_panel.md).
- **FLAG (missing):** there is no workflow diagram. The closest existing figures are `results/thesis_figures/snp_selection_funnel.*` (counts per step) and [docs/paired_scores_example.png](../docs/paired_scores_example.png). A method-level flowchart still needs drawing.
- **FLAG (inconsistent):** the scope list in Master_Thesis_V3.docx names pigmentation, oxidative stress, inflammation, ECM and genomic stability but leaves out mitochondrial function, which has 10 panel SNPs and two benchmarks (AST, grip strength). The pipeline also searches senescence and barrier.
- **QUESTION:** should 5.1 describe all eight domains as searched and six as populated, or should the thesis scope name six domains from the start?

## 5.2. Datasets, Sources, and Selection Criteria

Identify the datasets, their provenance, sample sizes, relevant metadata, and inclusion or exclusion criteria.

- **Cover:** the inputs for SNP selection, one short paragraph each with provenance, version and what is used:
  - GWAS Catalog v1.0 full associations ([data/gwas-catalog-download-associations-v1.0-full.tsv](../data/gwas-catalog-download-associations-v1.0-full.tsv)).
  - Human Protein Atlas consensus tissue RNA, skin nTPM ([data/rna_tissue_gtex.tsv](../data/rna_tissue_gtex.tsv)).
  - GTEx v10 significant variant–gene pairs for sun-exposed skin, non-sun-exposed skin and cultured fibroblasts ([data/GTEx_eQTL/](../data/GTEx_eQTL/)).
  - deCODE plasma pQTL summary statistics for 33 proteins ([data/pQTL/](../data/pQTL/)).
  - Reactome UniProt2Reactome (all levels) ([data/Reactome/](../data/Reactome/)).
  - PubMed via NCBI E-utilities ([pipeline/pubmed_client.py](../pipeline/pubmed_client.py)).
- **Cover:** the reference panel: 1000 Genomes high-coverage GRCh38, EUR super-population, 633 individuals (CEU 179, GBR 91, FIN 99, IBS 157, TSI 107), restricted to 525 pedigree founders. It is used for LD clumping, allele frequencies and as the scoring sample. Files: `European GRCh38 reference panel/output/README.md`, [pipeline/reference_samples.py](../pipeline/reference_samples.py).
- **Cover:** the discovery GWAS used for score weights (Step 10). A table works best here: trait, study, cohort/ancestry, N, build, effect unit and source link. Each record is in the settings JSON:
  - Skin colour and tanning: Farré et al., GCAT, GRCh37 → lifted over. [data/skin_colour_benchmark/](../data/skin_colour_benchmark/)
  - CRP (Said et al.) and IL-6 (Folkersen et al., SCALLOP). [data/inflammation_benchmark/](../data/inflammation_benchmark/)
  - GGT (Pazoki et al.) and LOX-1 (Folkersen et al., SCALLOP). [data/oxidative_stress_benchmark/](../data/oxidative_stress_benchmark/)
  - Actinic keratosis (FinnGen R12), AST (Sakaue et al.) and hand grip strength (Schoeler et al.). [data/ageing_domain_benchmarks/](../data/ageing_domain_benchmarks/)
- **Cover:** the nine published PGS from the PGS Catalog (harmonised GRCh38 files in `published_PGS/`, registry `BENCHMARKS` in [pipeline/pgs001897_benchmark.py](../pipeline/pgs001897_benchmark.py)). For each, give the PGS ID, trait, number of variants, development method and the publication.
- **Cover:** the Haworth et al. (2020) UK Biobank perceived-age (facial youthfulness) summary statistics used in the follow-up comparison ([pipeline/perceived_age_source.py](../pipeline/perceived_age_source.py); raw file `perceived_age_study/perceived_age_summary_results.txt`, gitignored).
- **FLAG (missing):** the release version and download date are not recorded for the GWAS Catalog, HPA or Reactome files (all three only carry file dates of 17 Sep 2026). The PubMed query date is also missing; the cache dates from about 29 Nov 2026. These need stating for reproducibility.
- **FLAG (missing):** the 1000 Genomes download is recorded without a checksum against an official release manifest (described as unauthenticated in the panel README). State the exact release and URL, and note the limitation.
- **QUESTION:** how were the 33 deCODE proteins chosen? (Domain genes with an available deCODE file? A manual pick?) The criterion needs to be written down. It also explains why the file count grew from 11 to 33 ([docs/corrections.md](../docs/corrections.md), entry 5).
- **QUESTION:** what were the selection criteria for the benchmark traits and published PGS? For example: must be in the PGS Catalog, GRCh38-harmonised, European-ancestry development sample, not developed in 1000G, and a discovery GWAS with signed effects available. Was there a ranked list of candidates per domain?

## 5.3. Data Quality Control and Preprocessing

Describe how data are checked, filtered, cleaned, normalized, or transformed before analysis. Explain the reasons for key thresholds.

- **Cover:** the GWAS Catalog filtering (Step 1):
  - A record needs both a domain gene (mapped/reported gene) and a whole-word trait keyword.
  - Step 1 applies no p-value cutoff of its own, so it relies on the Catalog's inclusion threshold.
  - Duplicate SNPs are reduced to the record with the minimum p-value.
  - Multi-SNP (haplotype or interaction) records are kept for the audit only.
  - A SNP that matches several domains is assigned one `PRIMARY_DOMAIN` by the fixed domain order in `config.DOMAIN_PRIORITY`.
  - Files: [pipeline/filter_gwas_catalog.py](../pipeline/filter_gwas_catalog.py), [pipeline/config.py](../pipeline/config.py).
- **Cover:** reference matching and LD clumping (Steps 8–9):
  - PLINK2 clumping within each domain, r² ≥ 0.20 within 500 kb, in the 525 EUR founders. The SNP ranked higher on biological evidence is kept, rather than the one with the lower p-value.
  - Unresolved SNPs (37): 18 missing from the reference, 12 ambiguous, 7 unevaluable.
  - Files: [pipeline/ld_clumping.py](../pipeline/ld_clumping.py), [docs/ld_clumping.md](../docs/ld_clumping.md), [docs/final_candidate_panel.md](../docs/final_candidate_panel.md).
- **Cover:** score eligibility (Step 11):
  - Alleles are harmonised to GRCh38 REF/ALT, and palindromic (A/T, C/G) SNPs that cannot be resolved are excluded.
  - Call-rate filters: samples ≥ 0.95, variants ≥ 0.98.
  - Within-trait LD clumping at the same r² 0.2 / 500 kb.
  - Missing dosages are imputed with the reference allele frequency.
  - GRCh37 sources (GCAT) are lifted over with the UCSC hg19ToHg38 chain, and REF/ALT is checked afterwards.
  - Files: [pipeline/score_eligibility.py](../pipeline/score_eligibility.py), [pipeline/gwas_effects.py](../pipeline/gwas_effects.py), `data/*/eligibility.json`.
- **Cover:** published-PGS preprocessing:
  - Variants are matched to the reference by position and allele pair, with position batches for large scores.
  - Effect direction is aligned.
  - Scores with "NR" weights (LOX-1, IL-6) are handled separately.
  - Files: [pipeline/pgs001897_benchmark.py](../pipeline/pgs001897_benchmark.py).
- **Cover:** perceived-age preprocessing: 177 lead SNPs at p < 5e-8 with INFO ≥ 0.8, lifted over from GRCh37 to GRCh38, and overlap with the panel removed. Files: [pipeline/perceived_age.py](../pipeline/perceived_age.py), [pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py).
- **Cover:** a brief pointer to the correction log, since the panel moved 145 → 142 → 140 → 141 during development ([docs/corrections.md](../docs/corrections.md)). Decide whether this belongs in Methods or in an appendix.
- **QUESTION (thresholds):** the guidance asks for the reasons behind key thresholds, and the repository gives none for:
  - r² 0.20 / 500 kb. It is a common clumping default; is there a citation you want to use?
  - Call rates 0.95 / 0.98. These are PLINK-style QC conventions.
  - INFO ≥ 0.8.
  - Using p < 5e-8 for the perceived-age leads but no p-value cutoff in Step 1.

  Please confirm the intended reasons or point me to the papers you based them on.
- **QUESTION:** why is the primary domain chosen by a fixed domain order (genomic stability → mitochondrial → senescence → inflammation → oxidative stress → barrier → ECM → pigmentation) and not, say, by the strongest evidence? The order affects which domain a multi-domain SNP competes in.

## 5.4. Biological Analysis Methods

Explain the procedures used to investigate the biological questions, including assumptions, parameters, and relevant references.

- **Cover:** domain definitions: the gene list and keyword list per domain, plus the shared skin-ageing context keywords. Put the full lists in an appendix table ([pipeline/config.py](../pipeline/config.py)).
- **Cover:** the evidence layers and their 0–3 scoring:
  - Skin expression from HPA nTPM, binned at 1 / 10 / 100 ([pipeline/skin_expression.py](../pipeline/skin_expression.py)).
  - eQTL, GTEx v10 in three tissues: p tiers at 1e-8 / 1e-5 / 0.05, plus a multi-tissue bonus at ≥ 2 tissues, capped at 3 ([pipeline/eQTL_pQTL.py](../pipeline/eQTL_pQTL.py)).
  - pQTL from deCODE: p < 5e-8 ([pipeline/eQTL_pQTL.py](../pipeline/eQTL_pQTL.py)).
  - Literature: PubMed hit bins 0 / 1–10 / 11–100 / > 100 ([pipeline/literature_evidence.py](../pipeline/literature_evidence.py)).
  - Pathways: Reactome stable IDs per domain, in direct and related tiers ([pipeline/pathway_evidence.py](../pipeline/pathway_evidence.py), `PATHWAY_DOMAIN_IDS`).
- **Cover:** the priority score (Step 6):
  - 2 × pathway + 1.5 × eQTL + 1.5 × pQTL + 1 × expression + 0.5 × literature, with a maximum of 19.5.
  - Priority classes: high ≥ 40 % of the maximum, medium ≥ 35 % (`SNP_PRIORITY_SCORE_WEIGHTS`, `PRIORITY_HIGH_FRACTION`, `PRIORITY_MEDIUM_FRACTION`).
  - Files: [pipeline/snp_priority_score.py](../pipeline/snp_priority_score.py), [docs/biological_prioritization.md](../docs/biological_prioritization.md).
- **Cover:** the within-domain ranking (Step 7): competition ranks, and the percentile 1 − (rank − 1)/(n − 1) ([pipeline/domain_ranking.py](../pipeline/domain_ranking.py)).
- **Cover:** the biological weighting used in scoring (Step 12): weight = β × (1 + 0.10 × L), where L is the number of supported layers among eQTL, pQTL and skin expression ([pipeline/paired_scores.py](../pipeline/paired_scores.py), `BIOLOGICAL_INCREMENT`).
- **Cover:** the assumptions to state explicitly:
  - The nearest or mapped gene is treated as the causal gene.
  - Plasma pQTL and GTEx tissue eQTL are used as proxies for skin biology.
  - Literature counts reflect research attention, not effect size.
  - Each layer is counted independently, even though the layers are correlated.
- **QUESTION:** where do the domain gene and keyword lists come from? (A review such as the hallmarks of skin ageing, your own curation, or both?) A citation is needed. If they were curated by hand, say so and list them in an appendix.
- **QUESTION:** what is the rationale for the weights 2 / 1.5 / 1.5 / 1 / 0.5, the 40 % / 35 % class cutoffs and the 0.10 increment? If they were set a priori by judgement, the text should say that and point to the sensitivity analysis (increments 0–1.0, [scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py)) as the robustness check. No sensitivity analysis exists for the Step 6 weights themselves.
- **FLAG:** the priority classes (high, medium) are computed but not used downstream; the panel is defined by LD retention. Check whether they still need describing.

## 5.5. Experimental Design and Validation Strategy

Describe how experiments and validation are organized. Where relevant, explain data splitting, independent validation, controls, replication, and prevention of data leakage.

- **Cover:** there is no training/test split and no phenotyped target sample. The 525 EUR founders serve as both the scoring sample and the reference (I = R). Validation is therefore agreement with established scores, not prediction. State this as a design limitation.
- **Cover:** controls and comparators within the design:
  - The GWAS-weighted score (β only) is the internal baseline for the biological weighting.
  - The equal-weighted score (sign of β) is a second reference.
  - Lead-SNP and top-k scores test whether agreement depends on one locus ([scripts/scoring_comparison.py](../scripts/scoring_comparison.py)).
- **Cover:** leakage and sample overlap:
  - LOX-1 and IL-6 share discovery data (SCALLOP) with their published scores, so agreement is expected to be inflated.
  - Several discovery GWAS and published PGS draw on UK Biobank or FinnGen.
  - The regional-overlap analysis ([scripts/regional_overlap.py](../scripts/regional_overlap.py), ±500 kb and ±1 Mb) quantifies how much of the agreement comes from shared loci.
  - Perceived age: removing overlapping SNPs keeps the comparison from being circular.
- **Cover:** replication and determinism: fixed bootstrap seed 20261207 with a fresh generator per comparison; a hash-chained manifest per output.
- **FLAG (inconsistent):** the guidance mentions "independent validation". There is none, so say explicitly that predictive validation is out of scope (consistent with the framing in Master_Thesis_V3).
- **QUESTION:** should the leakage cases (LOX-1, IL-6) stay in the main results with a caveat, or move to a sensitivity table?

## 5.6. How would you actually compare them?

There are three different types of comparison, and they answer different research questions.

- **FLAG:** this heading reads like a working note rather than a thesis heading. Suggested title: "Comparison Framework" or "Comparison Types and Research Questions".
- **Cover (my reading of the three types; please confirm):**
  1. **Within-locus weighting comparison.** Weighted, equal and biological scores built on the same SNPs, compared by Δρ with a paired bootstrap. Question: does biological weighting change the profile?
  2. **External agreement.** Each domain score against a published PGS for the same or a proxy trait. Question: does the panel capture known polygenic signal?
  3. **Decomposition and robustness.** Lead SNP and top-k against the full score, regional overlap, and the increment sensitivity. Question: is agreement driven by a few loci, and is it robust to selection and weighting choices? This matches sub-question 3 in Master_Thesis_V3.
- **Alternative:** the third type could instead be the **perceived-age domain comparison** (Step 7 and Step 9 panels against the Haworth leads).
- **QUESTION:** which three comparisons did you mean? Depending on the answer, 5.6 should either stay a short overview that 5.7 and 5.8 then detail, or be merged into 5.7 to avoid repetition.

## 5.7. Baseline Methods and Benchmarking

Identify the tools or reference approaches used for comparison and describe how you ensure comparisons are fair and reproducible.

- **Cover:** the nine published benchmark PGS in ten comparisons:

  | Score | Trait | Domain | Notes |
  |---|---|---|---|
  | PGS001897 | Skin colour | Pigmentation | |
  | PGS001937 | Tanning | Pigmentation | |
  | PGS004336 | GGT | Oxidative stress | |
  | PGS000260 | LOX-1 | Oxidative stress | |
  | PGS004335 | CRP | Inflammation | |
  | PGS000252 | IL-6 | Inflammation | |
  | PGS020001 | Actinic keratosis | Genomic stability; ECM | Reused for ECM |
  | PGS004721 | AST | Mitochondrial function | |
  | PGS002143 | Hand grip strength | Mitochondrial function | Reverse direction |

  Source: [pipeline/pgs001897_benchmark.py](../pipeline/pgs001897_benchmark.py), `BENCHMARKS`.
- **Cover:** fairness rules:
  - The same 525 samples are used for all scores.
  - The same GRCh38 harmonisation and allele matching apply throughout.
  - Effect direction is aligned before correlating, with the reverse direction for grip strength set in the benchmark registry.
  - The published score is used as distributed, without re-weighting.
  - Matching statistics (variants matched or dropped) are reported per score.
- **Cover:** internal baselines: the GWAS-weighted score as the conventional comparator, plus the lead-SNP and top-k scores.
- **Cover:** reproducibility. One command per benchmark with a recorded score SHA-256; outputs go to `results/scores/<trait>/benchmarks/` and are summarised in `results/scores/benchmark_summary.tsv`.
- **Cover:** the exclusion of PGS000017 (IBD) and the reason for it. State the reason in one sentence.
- **FLAG:** the module name `pgs001897_benchmark.py` dates from when there was a single benchmark. It now runs all nine scores. In the text, describe it as the "benchmark module", or consider renaming it later in code (not part of this edit).
- **FLAG (leftover):** [data/inflammation_benchmark/ibd_effects.tsv](../data/inflammation_benchmark/ibd_effects.tsv) is still in the repository after the IBD drop (the settings file was removed).
- **FLAG:** IL-6 (PGS000252) is dominated by the HLA region. Mention this, because it limits how far the IL-6 comparison can be interpreted.
- **QUESTION:** what is the rationale for the proxy traits?
  - AST and grip strength for mitochondrial function.
  - GGT and LOX-1 for oxidative stress.
  - Actinic keratosis for genomic stability, and reused for ECM because no ECM-specific score was found.

  The thesis needs one justification sentence for each, and ideally a citation.
- **QUESTION:** what was the reason for dropping IBD? Was it the off-skin phenotype, the HLA dominance, or the overlap with the CRP and IL-6 comparisons?

## 5.8. Evaluation Metrics and Statistical Analyses

Define the performance measures and statistical tests used. Explain uncertainty estimates, significance thresholds, and multiple-testing corrections where applicable.

- **Cover:** the primary metric is Spearman ρ between a panel score and the published PGS, across the 525 founders. Justify the choice: it is rank-based and robust to different scales and to non-normal scores.
- **Cover:** uncertainty:
  - Fisher-z intervals with the Bonett–Wright SE, √[(1 + ρ²/2)/(n − 3)].
  - Percentile bootstrap, B = 10,000, seed 20261207, fresh generator per comparison.
  - Paired bootstrap for Δρ between weighting schemes on the same samples.
  - Files: [scripts/thesis_figures.py](../scripts/thesis_figures.py), [docs/benchmark_confidence_intervals.md](../docs/benchmark_confidence_intervals.md), `results/thesis_figures/benchmark_summary_ci.tsv`.
- **Cover:** the follow-up metrics:
  - Change in ρ across biological increments 0, 0.1, 0.25, 0.5 and 1.0 ([scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py)).
  - Fraction of ρ retained by the lead-SNP and top-k scores ([scripts/scoring_comparison.py](../scripts/scoring_comparison.py)).
  - Regional-overlap ρ at ±500 kb and ±1 Mb ([scripts/regional_overlap.py](../scripts/regional_overlap.py)).
  - Perceived-age overlap counts ([pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py)).
- **Cover:** standardisation: scores are z-scored against the reference mean and SD (Step 13, [pipeline/score_standardization.py](../pipeline/score_standardization.py)).
- **Cover:** how borderline intervals are worded. For tanning and skin colour at increment 0.5, one bound lies within 0.0003 of zero, so the text should say they "touch zero" rather than calling them significant or non-significant. No formal rule for this exists yet; state one if you want it.
- **FLAG (missing):** there is no multiple-testing correction. At n = 525, |ρ| ≈ 0.09 already reaches p < 0.05, so significance is a weak criterion here and effect size with CI should lead.
- **QUESTION:** report the analysis as explicitly exploratory, with CIs and no p-values, or add a Bonferroni or FDR correction over the 10 primary comparisons? My recommendation is exploratory with CIs, which is consistent with the framing.

## 5.9. Ethics, Data Access, and Reproducibility

Describe relevant approvals, privacy protections, access restrictions, and licences. Explain how code, data, parameters, and software environments are recorded or shared.

- **Cover:** only public summary statistics and the open-access 1000 Genomes data are used. No individual-level data were collected, and no restricted-access data are used.
- **Cover:** the licence and terms of use for each source:
  - GWAS Catalog, Reactome and HPA: open, with a citation requirement.
  - GTEx: open-access summary data.
  - deCODE: terms of use on download.
  - PGS Catalog: score licences vary per score.
  - FinnGen: public release terms.
  - SCALLOP / Zenodo: record licence.
- **Cover:** what is recorded for reproducibility:
  - A JSON manifest per step with input and output SHA-256 hashes and parameters.
  - Fixed seeds.
  - Pinned requirements ([requirements.txt](../requirements.txt), [requirements-dev.txt](../requirements-dev.txt)).
  - Python ≥ 3.10 (run on 3.13.7) and PLINK v2.0.0-a.7.10 (29 Sep 2026).
  - 433 pytest tests, with CI on Python 3.10–3.12.
  - The correction log ([docs/corrections.md](../docs/corrections.md)).
- **FLAG (overlap):** chapter 6 (System Design and Implementation) also covers the manifests, tests and CI. Keep 5.9 to what was recorded and point to chapter 6 for how.
- **FLAG:** the manifests contain absolute local paths. You chose to leave them, so mention that they are machine-specific and that the hashes, not the paths, identify the inputs.
- **QUESTION:** does your institution require an ethics statement or a waiver for secondary analysis of public summary data? If not, one sentence saying no approval was needed is usually enough.

### 5.9.1. Data and code availability

- **Cover:** the repository URL, the MIT licence ([pyproject.toml](../pyproject.toml)), and a frozen release tag or commit for the thesis version (currently main at `e18e89f`). Suggestion: tag a release and archive it on Zenodo for a DOI.
- **Cover:** what is not redistributed: the GWAS Catalog, GTEx, deCODE, 1000 Genomes, published PGS (`published_PGS/**/*.gz`) and perceived-age raw files. For each, give the source URL and the expected SHA-256 from the manifests.
- **Cover:** what is included: the curated effect tables (`data/*/*_effects.tsv`), the settings JSON files, the result tables and the figures.
- **QUESTION:** is the GitHub repository public, or will it be made public at submission? Will you tag and archive a frozen version?
