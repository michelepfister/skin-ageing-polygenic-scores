# 5. Materials and Methods

Explain how the research is conducted and evaluated in enough detail to support reproduction.

> Key for the review bullets below: **Cover** = content to write; **Files** = where the facts live; **FLAG** = outdated, missing or inconsistent; **QUESTION** = a decision whose rationale I could not find in the repository. Delete this block and the bullets once the text is drafted.

## 5.1. Overall Study Design

Describe the full research workflow, from input data to evaluation and biological interpretation. A workflow diagram is useful here.

### Draft

This study used an exploratory, comparative design. All analyses were carried out in silico, using publicly available GWAS summary statistics, functional annotation resources and a public genotype reference panel. No phenotyped target sample independent of the discovery data was available. The analyses therefore do not estimate predictive performance. Instead, they examine how biologically prioritised variant sets translate into domain-specific polygenic scores, how these scores relate to established polygenic scores (PGS) for related traits, and how robust that relationship is to alternative variant-selection and weighting strategies.

The study is organised around eight biological domains of skin ageing: genomic stability, mitochondrial function, cellular senescence, inflammation, oxidative stress, barrier and epidermal maintenance, extracellular matrix (ECM), and pigmentation. Each domain is defined by a curated gene list and a list of trait keywords (Section 5.4). All eight domains were carried through the full workflow. Cellular senescence and barrier and epidermal maintenance yielded no candidate variants, and they are reported as empty domains rather than removed from the framework.

The workflow has three stages (Figure 5.1).

**Stage 1: candidate selection and prioritisation.** Candidate single-nucleotide polymorphisms (SNPs) were extracted from the GWAS Catalog. An association was retained when it was reported for a gene in a domain's gene list and its trait matched one of that domain's keywords. Each candidate was then annotated with five lines of biological evidence:

- expression of the associated gene in skin, from the Human Protein Atlas;
- expression quantitative trait loci (eQTL) in sun-exposed skin, non-sun-exposed skin and cultured fibroblasts, from GTEx v10;
- protein quantitative trait loci (pQTL) in plasma, from deCODE;
- literature support from PubMed;
- pathway membership from Reactome.

The evidence layers were combined into a weighted priority score. Candidates were then ranked within their domain, so that each domain's ranking is independent of the number and strength of candidates in other domains.

**Stage 2: two parallel products of the domain ranking.** The within-domain ranking feeds two separate products.

- The first is the *domain candidate panel*. Candidates were clumped for linkage disequilibrium (LD) within each domain using a European reference panel. Where two candidates were in LD, the one ranked higher on biological evidence was kept, rather than the one with the smaller GWAS p-value. The panel describes which loci are best supported within each domain, independently of any particular trait.
- The second is a set of *trait-specific polygenic scores*. These scores test whether the prioritised loci carry polygenic signal for measurable traits linked to each domain. For each of nine benchmark traits:
  - signed effect sizes were taken from a documented discovery GWAS for the ranked candidates that were present in that GWAS;
  - alleles were harmonised to the reference panel;
  - the selected SNPs were LD-clumped again, within the trait;
  - scores were calculated separately for each domain under three weighting schemes: GWAS effect size, equal weights carrying only the effect direction, and effect size up-weighted by the number of supporting functional evidence layers;
  - each score was standardised against the reference distribution.

Scores were calculated in the 525 unrelated European founders of the 1000 Genomes Project high-coverage GRCh38 panel, which also served as the LD reference. Because the trait-specific scores are built from the domain ranking with their own LD clumping, they can include SNPs that are absent from the domain panel. This happens when a panel SNP has no effect estimate in the trait's discovery GWAS and a correlated, lower-ranked SNP does. Building both products from the same ranking keeps them comparable while letting each meet its own independence requirement.

**Stage 3: evaluation.** Three types of comparison were made (Section 5.6):

1. the three weighting schemes were compared on identical SNPs and samples;
2. each trait-specific score was compared with a published PGS for the same or a related trait from the PGS Catalog;
3. agreement was decomposed into the contributions of individual SNPs and genomic regions, and its sensitivity to analysis choices was assessed.

The primary benchmark set comprises eight comparisons covering seven traits, with one score evaluated in two domains. Two further comparisons, for the plasma proteins LOX-1 and IL-6, are reported as a sensitivity analysis because their discovery GWAS and published scores derive from the same study. Separately, domain scores weighted by perceived-age effects were compared with a score built from the genome-wide significant loci for perceived facial age (Section 5.7.1). The biological interpretation draws on the domain composition of the panel, the evidence layers supporting the retained SNPs, and the loci and regions that drive agreement with the published scores.

The workflow is implemented as a step-wise Python pipeline, described in Chapter 6. From LD clumping onwards, every step records the hashes of its inputs and outputs, so each result can be traced to the exact data and parameters that produced it (Section 5.9).

> **Figure 5.1 (to draw).** Workflow overview. Left column, Stage 1: GWAS Catalog → domain filter (genes + keywords) → five evidence layers → priority score → within-domain ranking. The ranking then branches into Stage 2: the right branch is within-domain LD clumping → domain candidate panel; the left branch is discovery GWAS effects → harmonisation and trait-level LD clumping → weighted / equal / biological scores → standardisation. The score branch leads into Stage 3: comparison with published PGS, weighting comparison, decomposition and sensitivity. A side box holds the perceived-age comparison, fed from the domain ranking and the panel. Show the reference panel (1000G EUR founders, n = 525) as a shared input to both LD clumping steps and to scoring.

### Notes for 5.1 (delete before submission)

- **Counts kept out of Methods on purpose:** 267 candidates, 141 panel SNPs and the per-domain numbers belong in the Results chapter. The table below is for your reference:

  | Domain | Step 1 candidates | Panel SNPs | Benchmark traits |
  |---|---|---|---|
  | Genomic stability | 101 | 51 | Actinic keratosis |
  | Pigmentation | 80 | 41 | Skin colour, ease of tanning |
  | Oxidative stress | 39 | 20 | GGT (LOX-1 in sensitivity) |
  | Inflammation | 28 | 16 | CRP (IL-6 in sensitivity) |
  | Mitochondrial function | 15 | 10 | AST, hand grip strength |
  | ECM | 4 | 3 | Actinic keratosis |
  | Cellular senescence | 0 | 0 | – |
  | Barrier/epidermal maintenance | 0 | 0 | – |
- **Still open:** Figure 5.1 needs drawing. The scope list in Master_Thesis_V3.docx should name all eight domains.
- **Citations to add where each resource first appears:** 5.2 is the natural place, but if you cite in 5.1, use GWAS Catalog (Sollis et al. 2023), Human Protein Atlas (Uhlén et al. 2015), GTEx (GTEx Consortium 2020), deCODE (Ferkingstad et al. 2021), Reactome, PGS Catalog (Lambert et al.), and 1000 Genomes high coverage (Byrska-Bishop et al. 2022).

## 5.2. Datasets, Sources, and Selection Criteria

Identify the datasets, their provenance, sample sizes, relevant metadata, and inclusion or exclusion criteria.

### Draft

All data used in this study are publicly available summary-level data or open-access genotype data. They fall into five groups: variant–trait associations used to select candidates, functional annotation resources used to prioritise them, a genotype reference panel, discovery GWAS used to weight the trait-specific scores, and published polygenic scores used as benchmarks. Table 5.1 summarises the resources; the paragraphs below describe each one and how it was used.

**Variant–trait associations.** Candidate SNPs were drawn from the NHGRI-EBI GWAS Catalog (Sollis et al., 2023), using the full associations file (v1.0). The release used contains 1,142,122 curated associations from 6,787 publications, the most recent added on 29 May 2026. The Catalog only includes associations with p < 1 × 10⁻⁵, so this threshold applies to every candidate. An association was eligible if its reported or mapped gene belonged to a domain gene list and its trait description matched one of that domain's keywords (Sections 5.3 and 5.4). Associations reported for more than one SNP, such as haplotypes and SNP–SNP interactions, were recorded but not used.

**Functional annotation resources.** Five resources supplied the evidence layers used for prioritisation.

- *Skin expression.* Normalised transcript abundance (nTPM) in skin was taken from the Human Protein Atlas "RNA GTEx tissue gene data" file (Uhlén et al., 2015), which covers 20,162 genes in 36 tissues.
- *Expression QTL.* Significant variant–gene pairs and the corresponding eGene tables were taken from GTEx v10 (GTEx Consortium, 2020) for three tissues relevant to skin ageing: sun-exposed skin (lower leg), non-sun-exposed skin (suprapubic) and cultured dermal fibroblasts. Only pairs passing GTEx's own significance threshold are distributed, so no further filtering was applied at this stage.
- *Protein QTL.* Plasma pQTL summary statistics were obtained from the deCODE study of 4,907 SomaScan aptamers measured in 35,559 Icelanders (Ferkingstad et al., 2021). The analysis used deCODE plasma pQTL summary statistics for 33 proteins. The accompanying annotation and excluded-variant files were not used.
- *Literature.* Gene-level publication counts were retrieved from PubMed through the NCBI E-utilities API. Each gene symbol was combined with four general skin-ageing terms and a balanced set of four terms from each of the eight domains (Section 5.4).
- *Pathways.* Pathway membership was taken from the Reactome UniProt-to-pathway mapping file covering all hierarchy levels (UniProt2Reactome_All_Levels; Milacic et al., 2024). Gene symbols were mapped to UniProt accessions through the UniProt REST API.

**Genotype reference panel.** Linkage disequilibrium, allele frequencies and all individual-level scores were computed in the European subset of the 1000 Genomes Project high-coverage collection (Byrska-Bishop et al., 2022). The collection comprises 3,202 individuals sequenced to 30× and called on GRCh38. The 633 individuals of the European super-population were extracted (CEU 179, FIN 99, GBR 91, IBS 157, TSI 107), and the analyses were restricted to the 525 pedigree founders, to exclude close relatives. No variant filters were applied when the panel was prepared; variant-level quality control was applied per analysis (Section 5.3). The genotype files were obtained in PLINK 2 format from the PLINK resources page. The exact upstream release could not be authenticated by checksum; the local files are fingerprinted instead (Section 5.9).

**Discovery GWAS for trait-specific scores.** For each benchmark trait, signed effect estimates were obtained from the selected discovery GWAS (Table 5.2). Effects were taken from the GWAS Catalog harmonised files where available. Otherwise they were taken from the study's own release, and positions were mapped to GRCh38 with the UCSC liftOver chain. Every extract records the checksum of its source file.

*Table 5.2. Discovery GWAS used to weight the trait-specific scores.*

| Trait | Domain | Study | Cohort and ancestry | Sample size | Source build | Effect scale |
|---|---|---|---|---|---|---|
| Skin colour | Pigmentation | Farré et al. (2023) | GCAT, Iberian | 4,985 | GRCh37 | Colour category (1–5) |
| Ease of tanning | Pigmentation | Farré et al. (2023) | GCAT, Iberian | 4,973 | GRCh37 | Tanning category (0–3) |
| C-reactive protein | Inflammation | Said et al. (2022) | UK Biobank and CHARGE, European | 575,531 | GRCh38 | ln(mg/L) |
| IL-6 protein level† | Inflammation | Folkersen et al. (2020) | SCALLOP CVD-I, European | [N] | GRCh37 | Standardised NPX |
| Gamma-glutamyltransferase | Oxidative stress | Pazoki et al. (2021) | UK Biobank, European | 437,194 | GRCh38 | log10(U/L) |
| LOX-1 protein level† | Oxidative stress | Folkersen et al. (2020) | SCALLOP CVD-I, European | [N] | GRCh37 | Standardised NPX |
| Actinic keratosis | Genomic stability; ECM | FinnGen R12 | Finnish | 15,597 cases, 482,972 controls | GRCh38 | log-odds |
| Aspartate aminotransferase | Mitochondrial function | Sakaue et al. (2021) | UK Biobank and Biobank Japan, European and East Asian | [N] | GRCh38 | Transformed AST |
| Hand grip strength | Mitochondrial function | Schoeler et al. (2025) | UK Biobank, European | 404,112 | GRCh38 | Age-adjusted grip strength |

† Reported as a sensitivity analysis, because the discovery GWAS also supplied the data for the published benchmark score (Section 5.5).

**Published polygenic scores.** For each benchmark trait, one published PGS was taken from the PGS Catalog (Lambert et al., 2021), using harmonised GRCh38 scoring files, and evaluated in the 525 European-ancestry founders (Table 5.3). Nine scores were included. The actinic keratosis score serves as the benchmark for both the genomic stability and the ECM domain.

*Table 5.3. Published polygenic scores used as benchmarks.*

| PGS ID | Trait | Publication | Method | Variants | Weights |
|---|---|---|---|---|---|
| PGS001897 | Skin colour | Privé et al. (2022) | Penalised regression | 15,817 | Beta |
| PGS001937 | Ease of tanning | Privé et al. (2022) | Penalised regression | 16,197 | Beta |
| PGS004335 | C-reactive protein | Jung et al. (2024) | [method] | 1,059,939 | Beta |
| PGS000252 | IL-6 protein level† | Folkersen et al. (2020) | LDpred | 552,426 | Not reported |
| PGS004336 | Gamma-glutamyltransferase | Jung et al. (2024) | [method] | 1,059,939 | Beta |
| PGS000260 | LOX-1 protein level† | Folkersen et al. (2020) | LDpred | 552,045 | Not reported |
| PGS020001 | Actinic keratosis | Parasuraman et al. (2026) | SBayesRC | 6,794,567 | Beta |
| PGS004721 | Aspartate aminotransferase | Truong et al. (2024) | PRSmixPlus | 1,196,185 | Beta |
| PGS002143 | Hand grip strength | Privé et al. (2022) | LDpred2 | 966,283 | Beta |

† Sensitivity analysis (Section 5.5).

**Perceived facial age.** For the separate perceived-age comparison (Section 5.7.1), genome-wide summary statistics for self-reported youthful appearance were obtained from Haworth et al. (2020). The study is a UK Biobank GWAS of [N] participants of European ancestry, in which participants reported whether others say they look younger than, older than or about their age. The data were taken from the University of Bristol data repository (GRCh37, BOLT-LMM).

*Table 5.1 (to build): one row per resource with version or release, access date, build and use in the workflow. The open release details are listed in the notes below.*

### Notes for 5.2 (delete before submission)

- **Missing details (placeholders in the text):**
  - Sample sizes for SCALLOP CVD-I (IL-6 and LOX-1), Sakaue et al. (AST) and Haworth et al. (perceived age). They are in the papers; the settings files don't record them.
  - The development method for the two Jung et al. (2024) scores, PGS004335 and PGS004336.
- **Release versions and download dates for Table 5.1** are not recorded for the GWAS Catalog, the HPA file, Reactome or the 1000 Genomes files. All of them carry the file date 17 Sep 2026. The PubMed queries date from about 29 Nov 2026, judging by the cache. The GWAS Catalog's most recent "date added" (29 May 2026) is the best available stand-in for its release. If you have any download notes, add the dates; otherwise state the file dates and the limitation.
- **Selection rules removed (your decision):** the draft no longer states a rule for choosing the 33 deCODE proteins, the discovery GWAS or the published scores, because none is documented. An examiner may still ask how they were chosen, so a sentence on how you chose them may be worth adding.
  - The PAPOLG pQTL file was tested against 244 of the 267 candidates, and none reached p < 5e-8.
- **Ancestry mismatch to mention (here or in 5.5):** the skin colour and tanning effects come from an Iberian cohort and the AST GWAS includes East Asian participants, while scoring is in European individuals. FinnGen is Finnish only.
- **Citations to check:** the year and author for each entry above, especially Milacic et al. (2024) for Reactome; I used the latest Reactome paper I know of, so choose the one matching your release. Also check Uhlén et al. (2015) and the Ferkingstad sample figures (4,907 aptamers, 35,559 individuals).
- **Outdated repository doc (not edited):** [docs/biological_prioritization.md](../docs/biological_prioritization.md) (around line 120) still says that pQTL evidence covers only the GSTs, GSR, GSS, APOE and APOC1.
- **Local file:** `published_PGS/inflammation/PGS000017_hmPOS_GRCh38.txt.gz`, the IBD score, is still on disk. It is gitignored and nothing reads it.

## 5.3. Data Quality Control and Preprocessing

Describe how data are checked, filtered, cleaned, normalized, or transformed before analysis. Explain the reasons for key thresholds.

### Draft

Quality control was applied at each stage of the workflow rather than once at the start, because each stage draws on a different resource. Every exclusion is recorded with its reason in an audit table next to the stage's output. Excluded variants can therefore be traced and counted, and are never silently lost. Errors found during development were corrected and all affected steps rerun; Appendix X lists each change and its effect.

**Candidate extraction from the GWAS Catalog.** An association was retained only if both of two conditions held:

- a domain gene appeared in its reported or mapped gene field. Gene symbols were matched as whole words, ignoring case.
- a domain keyword appeared in its trait description. Keywords were matched as whole words or phrases; spaces and hyphens were treated as interchangeable, and a regular plural ending was accepted. Matches inside longer words were not counted, so that, for example, "redox" does not match "thioredoxin" and "collagen" does not match "collagenase".

Requiring both conditions prevents pleiotropic genes from drawing in associations with unrelated traits. Associations without an rsID were excluded. Associations reported for several SNPs jointly, that is haplotypes and SNP–SNP interactions, were also excluded from selection, because their p-value and risk allele describe the combination rather than any single variant. Such records were kept in a separate ledger, and a SNP listed in one was retained only if it also had a qualifying single-SNP association.

Where a SNP was retained from several associations, only the association with the lowest p-value was kept, and that association determined the SNP's domain. Remaining ties were broken by a fixed ordering of record fields and, last, by a fixed domain order. In the reported run no association matched more than one domain, so the domain order was never used.

No p-value threshold was applied beyond the Catalog's own inclusion criterion of p < 1 × 10⁻⁵ (Sollis et al., 2023). This was a deliberate choice. Candidates are prioritised on biological evidence (Section 5.4), and the GWAS p-value is kept as a separate annotation rather than being combined with that evidence. As a consequence, some candidates do not reach conventional genome-wide significance (p < 5 × 10⁻⁸). These are identified in the results.

**Annotation matching.** Catalog gene fields that list several genes, as comma-separated lists or as intergenic pairs written "A – B", were split into individual symbols, and each symbol was annotated separately (Section 5.4).

- *eQTL.* Candidates were matched to GTEx variant–gene pairs on GRCh38 position. Because GTEx anchors insertions and deletions one base before the Catalog coordinate, indel positions were shifted by one base before matching. Where the Catalog reports the risk allele, it had to be the GTEx reference or alternative allele, on either strand.
- *pQTL.* Candidates were matched to the deCODE files by rsID.

Where a candidate matched several QTL records, it was summarised by the smallest p-value and the number of matches.

**Reference matching and LD clumping.** Candidates were matched to the 1000 Genomes European panel by rsID (Section 5.2). Three outcomes left a candidate unresolved:

- the rsID was absent from the panel;
- the rsID was ambiguous, because it identified more than one panel record;
- linkage disequilibrium could not be evaluated, because the variant was monomorphic or uncalled among the founders.

Unresolved candidates were not clumped and did not enter the domain panel. They are reported separately rather than assumed to be independent.

For the remaining candidates, pairwise r² was computed by PLINK 2 (Chang et al., 2015) from unphased genotype dosages in the 525 founders. Candidates were then clumped within each domain:

- SNPs were taken in order of their within-domain biological rank (Section 5.4), starting with the highest-ranked SNP. The priority score takes few distinct values, so tied ranks are common; ties were broken by the GWAS Catalog p-value and then by rsID.
- Each SNP, if not already removed, was retained, and every lower-ranked SNP of the same domain within 500 kb with r² ≥ 0.20 was removed.
- SNPs in different domains were never clumped against each other, so that each domain panel is complete in itself.

The threshold of r² ≥ 0.20 within 500 kb was set as a methodological assumption. It is stricter than the PLINK default (r² 0.5 within 250 kb) and less strict than the PRSice-2 default for clumping and thresholding (r² 0.1 within 250 kb; Choi & O'Reilly, 2019), with a wider window than either. These values were not varied in a sensitivity analysis, and LD estimated in Europeans does not establish redundancy in other ancestries. Pedigree founders are not guaranteed to be mutually unrelated, but they exclude the known parent–offspring relationships in the collection.

**Effect curation and allele harmonisation for the trait-specific scores.** For each benchmark trait, the effect allele, other allele and signed effect estimate of every ranked candidate present in the discovery GWAS were extracted and checked against the source (Section 5.2). Effects reported on GRCh37 were mapped to GRCh38 with the UCSC hg19-to-hg38 liftOver chain. Each mapped position and allele pair was confirmed against the reference panel, and the evidence for every mapping was recorded.

A variant was eligible for scoring only if all of the following held:

- it was an autosomal, biallelic single-nucleotide variant with two distinct alleles;
- its allele pair matched the reference panel's alleles, directly or on the opposite strand;
- its rsID identified a single panel record;
- it varied among the reference samples;
- its effect estimate was finite and non-zero.

Palindromic (A/T and C/G) variants were excluded unless documented strand evidence resolved them, because their strand cannot be inferred from the alleles alone.

Samples were required to have a call rate of at least 0.95 across the eligible variants, and variants a call rate of at least 0.98 across the samples. Both thresholds are conventional genotype quality-control safeguards (Marees et al., 2018). In this study they removed nothing: every sample and every scored variant had a call rate of 1.0, as expected for high-coverage sequence data.

The eligible variants of each trait were then clumped again with the same parameters (r² ≥ 0.20 within 500 kb). This time the order was by biological rank, then discovery p-value. The second clumping is needed because the domain panel can keep a SNP that lacks an effect estimate for the trait while removing a correlated SNP that has one. A missing genotype would have been replaced by twice the effect-allele frequency in the reference sample. No genotypes were missing, so no imputation occurred.

**Score standardisation.** Each raw score was standardised by subtracting its mean in the reference sample and dividing by its standard deviation there. Because the reference sample and the scoring sample are the same 525 founders, every standardised score has mean 0 and standard deviation 1 in the analysed sample. Scores on different scales, and from different weighting schemes, can therefore be compared directly.

**Published polygenic scores.** Each scoring file was checked against its header before use: the PGS identifier, GRCh38 harmonised positions, the declared weight type and the declared number of variants all had to agree. A published variant was excluded if any of the following applied:

- it lacked a harmonised position;
- it was not autosomal;
- its alleles were invalid or identical, or its other allele was missing and could not be taken from the PGS Catalog's Ensembl-based inference;
- it was a palindromic single-nucleotide variant;
- its weight was not a finite number.

Published variants were matched to the reference panel in one of two ways. For six scores, a variant needed an rsID; single-nucleotide variants were then matched by rsID and harmonised position, allowing for the opposite strand, and insertions and deletions required an exact match of position and allele sequence. The other three (actinic keratosis, aspartate aminotransferase and grip strength) were matched one chromosome at a time, to limit memory use, by harmonised position and allele pair, again allowing for the opposite strand; where the file gave an rsID, it had to agree with the panel's. In both cases, published variants matching more than one panel record, or mapping to the same panel record as another published variant, were excluded. Variants without an observed genotype in the reference sample were also excluded. For the two scores whose weight type the PGS Catalog lists as "not reported" (LOX-1 and IL-6), the weights were used as published.

Before any comparison, the domain score and the published score were oriented in the same direction. Where the published score points the other way, as for skin colour (higher means darker skin) and tanning (higher means tanning less readily), the domain score was reversed. For hand grip strength, both scores were reversed, so that higher values mean weaker grip, the direction associated with ageing. Reversing a score changes only the sign of a correlation, not its size.

**Perceived facial age.** From the Haworth et al. (2020) summary statistics, variants with p < 5 × 10⁻⁸ and an imputation quality (INFO) of at least 0.8 were selected. This is the conventional genome-wide significance level (Pe'er et al., 2008) and a common threshold for well-imputed variants. Unlike the Catalog-derived candidates, these variants have no prior inclusion threshold, so one had to be set explicitly.

The selected variants were mapped from GRCh37 to GRCh38 with the UCSC hg19-to-hg38 chain and harmonised against the reference panel as described above. They were then clumped at r² ≥ 0.20 within 500 kb, in order of p-value, to give one lead variant per locus. Each comparison was run twice: with all leads, and with the leads overlapping the domain SNPs removed, to avoid circularity. A lead counted as overlapping if it was the same SNP as a domain SNP, or lay within 500 kb of one with r² ≥ 0.20. A lead within 500 kb of a domain SNP whose LD with it could not be evaluated was also removed, as a precaution.

### Notes for 5.3 (delete before submission)

- **Counts belong in Results, not here.** For reference:
  - Step 8: of 267 candidates, 237 were matched to the reference panel; 18 were missing, 12 ambiguous and 7 unevaluable. 141 SNPs were retained and 89 clumped.
  - 15 candidates and 11 panel SNPs have p > 5e-8.
  - Perceived age: of 9,851,866 source rows, 5,395 reached p < 5e-8. Of these, 35 failed INFO ≥ 0.8, 817 were palindromic, 134 failed matching or identity checks, 2 were monomorphic and 4,230 were clumped, leaving 177 leads (`results/scores/perceived_age/benchmark_variant_audit.tsv`). (Corrected: this note first said 5,395 passed both p and INFO.)
  - The Step 11 exclusion reasons per trait are in `results/scores/<trait>/11_eligibility/eligibility_audit.tsv`.
- **Corrections appendix (added):** the sentence is at the end of the 5.3 opening paragraph. "Appendix X" is a placeholder; the appendix still needs to be built from [docs/corrections.md](../docs/corrections.md), keeping only changes that affected a reported number.
- **Two additions while drafting 5.4:** the Step 8 clumping order now says that tied ranks were broken by GWAS p-value, then rsID (`ld_clumping.py` sorts this way, and ties are frequent: 85 of the 101 genomic-stability candidates share a rank with another candidate). The eligibility list now includes "effect estimate finite and non-zero" (the `invalid_or_zero_weight` reason in Step 10).
- **5.2 fix:** the PubMed sentence now mentions the four shared skin-ageing terms. The query has 36 terms: 4 shared plus 4 per domain.
- **"Excluding known parent–offspring relationships":** this is how the 1000 Genomes pedigree file defines founders. Please check that it matches your understanding, or drop the sentence.
- **Citations to check:** Chang et al. (2015) for PLINK 2, Choi & O'Reilly (2019) for PRSice-2, Marees et al. (2018) and Pe'er et al. (2008).
- **README inconsistency (not edited):** the README's follow-up table says the perceived-age comparison needs the UCSC **hg38ToHg19** chain. The code uses **hg19-to-hg38** (`CHAIN_SHA256` in [pipeline/perceived_age_source.py](../pipeline/perceived_age_source.py) matches the chain recorded in [data/skin_colour_benchmark/README.md](../data/skin_colour_benchmark/README.md)). The IL-6 and LOX-1 extracts are the ones that use hg38ToHg19.
- **Moved to 5.4:** the max-over-genes rule, the evidence tiers and the pQTL significance cutoff are scoring choices, so 5.4 will describe them.

## 5.4. Biological Analysis Methods

Explain the procedures used to investigate the biological questions, including assumptions, parameters, and relevant references.

### Draft

Biological prioritisation asks which candidate SNPs have the most functional support for a role in skin biology. It ranks candidates and does not remove any: a candidate with no supporting evidence keeps the lowest score and stays in the ranking. Five evidence layers were scored on a common scale of 0 to 3 and combined into a weighted priority score. Candidates were then ranked within their domain. The ranking enters the rest of the workflow in two places: it sets the order of LD clumping, and so decides which SNP represents each locus in the panel (Section 5.3); and three of its layers supply the biological weights of the trait scores (see below).

**Biological domains.** Eight domains of skin ageing were defined: genomic stability, mitochondrial function, cellular senescence, inflammation, oxidative stress, epidermal barrier maintenance, extracellular matrix and pigmentation. Each domain is defined by a list of genes (10 to 44 per domain) and a list of trait keywords (9 to 14 per domain). Seven general skin-ageing terms, such as "photoaging" and "skin ageing", were added to every domain's keyword list. Candidates were assigned to domains by these lists, as described in Section 5.3. The lists were assembled for this study. The sources used to compile them were not documented, so they are given in full in Appendix Y, where they can be checked and reused. Three genes appear in two domains (TP53 in genomic stability and cellular senescence; IL6 and CXCL8 in cellular senescence and inflammation). Because no association matched more than one domain (Section 5.3), this overlap did not affect any assignment. All eight domains are part of the design, including those to which no candidate was assigned; the number of candidates per domain is reported in the results.

**Evidence layers.** Two of the layers describe the variant itself (eQTL and pQTL). The other three describe the genes the GWAS Catalog maps to it (pathway membership, skin expression and literature). Table 5.4 summarises the scoring.

*Table 5.4. Evidence layers and their scores.*

| Layer | Level | Source | 0 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|
| Pathway | gene, per domain | Reactome | no human pathway, or gene not mapped to UniProt | any other human pathway | related pathway of the domain | direct pathway of the domain |
| eQTL | variant | GTEx v10, three tissues | no significant pair | smallest p < 0.05 | smallest p < 10⁻⁵ | smallest p < 10⁻⁸ |
| pQTL | variant | deCODE, 33 proteins | no match, or smallest p ≥ 5 × 10⁻⁸ | – | 10⁻⁸ ≤ p < 5 × 10⁻⁸ | p < 10⁻⁸ |
| Skin expression | gene | Human Protein Atlas | nTPM < 1, or gene absent | 1 ≤ nTPM < 10 | 10 ≤ nTPM < 100 | nTPM ≥ 100 |
| Literature | gene | PubMed | 0 publications | 1–10 | 11–100 | > 100 |

*eQTL: one point is added, up to a maximum of 3, when the SNP is a significant eQTL in at least two of the three tissues.*

- *Pathway.* Each gene symbol was mapped to its reviewed human UniProt accession, and isoform suffixes were removed before matching to Reactome. Because the Reactome export covers all levels of the pathway hierarchy, a gene annotated to a subpathway also counts for its ancestor pathways. For each domain, a small set of Reactome pathways was chosen as "direct", describing the domain's core process, and a second set as "related", describing an adjacent or broader process (Appendix Y). For example, DNA Repair and Telomere Maintenance are direct pathways of genomic stability, and DNA Replication and Cell Cycle Checkpoints are related ones. A gene was scored against the domain of its SNP only.
- *eQTL.* Candidates were matched to the GTEx significant variant–gene pairs as described in Section 5.3. The score was based on the smallest nominal p-value among all matched pairs in the three tissues. Agreement across tissues was rewarded because an effect seen in more than one skin-related tissue is less likely to be a chance finding. The eQTL target gene does not have to be the gene the Catalog maps to the SNP; the layer rewards a regulatory effect of the variant, whatever gene it acts on.
- *pQTL.* The score was based on the smallest p-value across the 33 deCODE protein files. Unlike the GTEx files, these contain summary statistics for every tested variant, so a nominal p < 0.05 in one of 33 proteins is expected by chance. Support was therefore counted only at genome-wide significance (p < 5 × 10⁻⁸), and the eQTL tiers were applied above that cut-off. A supported pQTL thus scores 2 or 3.
- *Skin expression.* The nTPM value for skin was binned by order of magnitude, as is usual for expression data whose distribution spans several orders of magnitude. Genes absent from the file scored 0.
- *Literature.* For each gene, PubMed was searched for the gene symbol in the title or abstract, combined with any of 36 terms: four general skin-ageing terms and four terms from each of the eight domains (Appendix Y). Using the same number of terms per domain keeps any one domain from dominating the count through a larger vocabulary. Publication counts are highly skewed, so they were binned by order of magnitude.

Where a SNP maps to several genes, each gene-level layer took the highest score among them, so a SNP is credited with its best-supported gene for each layer. Missing evidence was scored 0. A score of 0 therefore means that no supporting evidence was available, not that the variant or gene was shown to have no function.

**Priority score.** The five layers were combined as

  priority score = 2 × pathway + 1.5 × eQTL + 1.5 × pQTL + 1 × skin expression + 0.5 × literature,

which ranges from 0 to 19.5. The weights are an exploratory choice that expresses a prior order of preference, not a fitted model. Pathway evidence receives the most weight because it links the gene to the domain's mechanism. The two QTL layers follow because they are measured functional effects of the variant. Skin expression is weighted less, because expression shows that a gene is active in skin but not that the variant affects it. Literature is weighted least, because publication counts reflect research attention as much as biology. All layers share the 0–3 scale, so no further rescaling was needed. The weights were not tuned on any outcome, and the ranking was not tested under other weights.

The GWAS p-value is not part of the priority score. It is kept as a separate annotation, because p-values from traits and studies of very different sizes are not comparable measures of biological relevance.

For description only, the score-ranked list was divided into three labels: the top 40 % of candidates were labelled high priority, the next 35 % medium and the rest low. These labels do not affect the panel or the scores.

**Within-domain ranking.** Candidates were ranked within their domain by priority score, from highest to lowest. Tied scores received the same rank, and the next rank was skipped accordingly (competition ranking). The rank r was also expressed as a percentile, 1 − (r − 1)/(n − 1), where n is the number of candidates in the domain, so that the best candidate in every domain has percentile 1 regardless of domain size. Ranking within domains rather than across all candidates prevents domains with more abundant annotation from filling the top of a single list.

**Biological weighting of the trait scores.** Each trait score is a weighted sum of effect-allele dosages over the retained SNPs of one trait and domain (Section 5.3). Three sets of weights were applied to the same SNPs:

- *GWAS-weighted:* the weight is the signed effect estimate β from the discovery GWAS.
- *Equal-weighted:* the weight is the sign of β, +1 or −1, so that every SNP counts equally.
- *Biologically weighted:* the weight is β × (1 + 0.10 × k), where k (0 to 3) is the number of supported layers among eQTL, pQTL and skin expression, and a layer counts as supported if its score is above 0.

The biological weight therefore raises a SNP's GWAS weight by 10 % for each supported layer, up to 30 %. It keeps the sign and the relative size of the GWAS effect and only shifts weight towards SNPs with measured functional support. Pathway and literature evidence were not counted, because they describe the curated role of a gene and the attention it has received, rather than molecular measurements of the variant or of the gene in tissue. The increment of 0.10 is an exploratory choice. Its influence was examined in a sensitivity analysis with increments of 0, 0.10, 0.25, 0.50 and 1.0 (Section 5.8). An increment of 0 reproduces the GWAS-weighted score.

**Assumptions.** The biological analysis rests on four assumptions, which are revisited in the discussion:

- The gene that the GWAS Catalog maps to a SNP is treated as the gene through which it acts. For intergenic SNPs and SNPs in gene-dense regions, this may be wrong.
- GTEx eQTL in two skin sites and cultured fibroblasts, and deCODE pQTL measured in plasma, are used as proxies for regulatory effects in ageing skin. The pQTL layer is limited to the 33 proteins analysed, which belong mainly to the oxidative-stress and inflammation domains, so candidates in other domains can rarely earn pQTL support.
- Publication counts measure research attention, not effect size, and favour well-studied genes.
- The five layers are scored independently, although they are correlated: a well-studied gene that is highly expressed in skin is also more likely to be annotated in Reactome. Their sum may count related evidence more than once and should not be read as five independent confirmations.

### Notes for 5.4 (delete before submission)

- **Counts for the results chapter, not here:**
  - Of the 267 candidates, 218 scored 3 for pathway and 197 scored 3 for literature, so these two layers discriminate little.
  - 40 candidates have pQTL support, all at score 3: 26 oxidative stress, 12 inflammation, 1 ECM, 1 pigmentation. The supporting proteins are mostly GSTM1 and GSTM4 (17 SNPs each), then STAT3, NFKB1 and CRP.
  - eQTL scores: 153 at 0, 22 at 1, 10 at 2, 82 at 3. Skin expression: 104 at 0, 94 at 1, 59 at 2, 10 at 3.
  - Priority score: median 8.5, range 0–18.5.
- **QUESTION, my wording:** the code does not document why pathway and literature are left out of k. The draft says they "describe the curated role of a gene and the attention it has received, rather than molecular measurements". Is that your reason? A second reason you could add: both layers are near saturation (see the counts above), so they would raise almost every SNP by the same amount.
- **QUESTION, my wording:** the reasons for the weight order (2 / 1.5 / 1.5 / 1 / 0.5) and for the multi-tissue bonus are written as I understand them from your answer ("exploratory choices") and from [docs/biological_prioritization.md](../docs/biological_prioritization.md). Please check that they say what you mean.
- **Limitation already stated in the text:** the Step 6 weights were not varied. If you want a sensitivity check, the simplest one is equal layer weights (all 1) and a Spearman correlation with the current within-domain ranks. Not run; tell me if you want it.
- **Appendix Y:** full gene lists, keyword lists, PubMed terms and Reactome IDs, from [pipeline/config.py](../pipeline/config.py). Not yet built.
- **"Gene absent from HPA scores 0":** in the code such genes are skipped in Step 2 and receive 0 through the default in Step 6. The draft describes the effect, which is the same.
- **5.5 can now refer back:** the GWAS-weighted and equal-weighted scores are defined here, so 5.5 only needs to say how they serve as comparators.
- **Citations to add:** Reactome (as in 5.2), UniProt (UniProt Consortium, 2023), and optionally a review for the competition-ranking or percentile definition (not necessary).

## 5.5. Experimental Design and Validation Strategy

Describe how experiments and validation are organized. Where relevant, explain data splitting, independent validation, controls, replication, and prevention of data leakage.

### Draft

**Validation by agreement, not prediction.** The study has no phenotyped target sample. The 525 European founders from 1000 Genomes have genotypes but no measurements of skin ageing or of the benchmark traits. The domain scores therefore cannot be validated by predicting an outcome, and there is no training–test split. Instead, each domain score was compared with an established polygenic score for a related trait, computed in the same individuals. Agreement between the two, measured as a rank correlation across individuals (Section 5.8), indicates that the domain score captures part of the same polygenic signal. This is a test of convergent validity. It does not show that a score predicts skin ageing, and predictive validation is outside the scope of this thesis.

The same 525 founders serve as the reference sample for LD estimation and standardisation and as the sample in which every score is compared. No phenotype is used at any of these stages, so the shared sample cannot leak outcome information into the scores. Standardisation in the same sample makes every score's mean 0 and standard deviation 1 by construction (Section 5.3); because this is a linear rescaling, it leaves the rank correlations unchanged.

**Units of comparison.** A comparison pairs one domain score with one published score. The primary analysis consists of eight comparisons on seven traits: skin colour and tanning (pigmentation), gamma-glutamyltransferase (oxidative stress), C-reactive protein (inflammation), actinic keratosis (genomic stability, and separately extracellular matrix), and aspartate aminotransferase and hand grip strength (mitochondrial function). The two plasma-protein comparisons, LOX-1 (oxidative stress) and IL-6 (inflammation), are reported as a sensitivity analysis, because their domain scores and published scores derive from the same discovery data (see below).

**Comparators within the design.** Each comparison was repeated with several versions of the domain score, which act as internal controls:

- The *GWAS-weighted* score is the conventional construction and serves as the baseline against which the other weightings are judged (Section 5.4).
- The *equal-weighted* score keeps only the direction of each effect. If it agrees as well as the GWAS-weighted score, the effect sizes add little beyond the choice of SNPs.
- The *biologically weighted* score tests whether shifting weight towards SNPs with functional support changes agreement. With an increment of 0 it is identical to the GWAS-weighted score, which was checked as part of the sensitivity analysis.
- *Lead-SNP and top-k scores* test whether agreement depends on a few loci. The retained SNPs of each comparison were ordered by discovery p-value, and scores were built from the first k SNPs (k = 1, 2, 3, 5, 10, 20, 30 and all), with the same GWAS weights. k = 1 is the strongest single SNP; k = all is the GWAS-weighted score.
- A *regional decomposition* tests where agreement comes from. Two scores built from independent loci are expected to be uncorrelated, so agreement should arise in the genomic regions they share. The published score was split into a regional part, its variants within 500 kb of any SNP of the domain score, and the remainder. The domain score was then correlated with each part. The analysis was repeated with a 1 Mb window to check that the result does not depend on the window width.

All versions of a domain score use the same SNPs, the same samples and the same published score, so their differences reflect only the construction being tested.

**Sample overlap.** The 1000 Genomes samples were not used to estimate any of the GWAS effects or published weights in this study, so the comparison sample is independent of the discovery data. The domain score and the published score of a comparison may, however, draw on the same discovery participants (Table 5.5). Where they do, the estimation errors in the two sets of weights are correlated, and agreement may be inflated. The overlap does not bias the scores towards the comparison sample, as overfitting to a target sample would; it means that some agreement may reflect shared data rather than shared biology.

*Table 5.5. Possible participant overlap between discovery GWAS and published score.*

| Trait | Discovery GWAS | Published score | Overlap |
|---|---|---|---|
| Skin colour, tanning | GCAT (Iberian cohort) | UK Biobank | none expected |
| Gamma-glutamyltransferase | UK Biobank | UK Biobank | possible |
| C-reactive protein | UK Biobank and CHARGE | UK Biobank | possible |
| Actinic keratosis | FinnGen R12 | includes FinnGen | possible |
| Aspartate aminotransferase | UK Biobank and Biobank Japan | All of Us; input scores unknown | unknown |
| Hand grip strength | UK Biobank | UK Biobank | possible |
| LOX-1, IL-6 (sensitivity) | SCALLOP | same SCALLOP meta-analysis | shared discovery data |

The regional decomposition addresses this concern in part: agreement that is confined to shared regions is consistent with both shared biology and shared data, whereas agreement outside them is not explained by the domain SNPs. For LOX-1 and IL-6, the published scores were built from the same meta-analysis that supplied the domain-score effects, so their agreement measures how two constructions differ given the same evidence. They are therefore kept out of the primary set.

For the comparison with perceived facial age (Section 5.7.1), the comparison was repeated after removing the lead variants that overlap a domain SNP (Section 5.3), so that agreement cannot come only from the domain SNPs themselves.

**Reproducibility checks.** Every bootstrap analysis used the fixed seed 20261207, with a new random-number generator for each comparison, so that results do not depend on the order in which comparisons are run. Each follow-up analysis verifies that it reproduces the main results before reporting anything new:

- the scoring comparison must recover the pipeline's GWAS-weighted score exactly from the stored per-SNP contributions;
- the sensitivity analysis must reproduce the reported agreement of the GWAS-weighted score, and of the biological score at an increment of 0.10;
- the two parts of the regional decomposition must add up to the full published score.

Every scoring step and every follow-up analysis writes a manifest with the hashes of its inputs and outputs and its parameters (Section 5.9).

### Notes for 5.5 (delete before submission)

- **Sources for Table 5.5:** the README in each benchmark data folder (`data/skin_colour_benchmark/`, `data/oxidative_stress_benchmark/`, `data/inflammation_benchmark/`, `data/ageing_domain_benchmarks/`). Two points to verify:
  - **Skin colour and tanning: "none expected".** It rests on GCAT being an independent Catalan cohort and the Privé et al. (2022) scores being trained in UK Biobank. Please confirm against Privé et al.
  - **AST: All of Us** is how the PGS Catalog lists training and evaluation for PGS004721. PRSmixPlus combines existing scores, whose cohorts the README calls unknown.
- **1000 Genomes as an independent sample:** the draft says the samples were not used to estimate any effects "in this study". I can't verify that no 1000 Genomes sample is in GCAT, FinnGen or UK Biobank. It is very unlikely, but that's why the sentence is narrow. Some published methods also use 1000 Genomes as an LD reference. That uses no phenotypes, so it does not affect the argument.
- **Jung et al. method:** [data/oxidative_stress_benchmark/README.md](../data/oxidative_stress_benchmark/README.md) says PGS004336 uses "LDpred2 weights from a UK Biobank training set". That may fill the [method] placeholder in Table 5.3 for both Jung scores. Please check it on the PGS Catalog page before using it.
- **Ordering in the top-k analysis:** the SNPs are ordered by discovery p-value, not by biological rank ([scripts/scoring_comparison.py](../scripts/scoring_comparison.py)). The draft says so. If you would also like a biological-rank ordering, it would be a new analysis.
- **Section numbers still to be fixed:** 5.7.1 (perceived age) and 5.9 are referenced as planned.
- **Still open from before (not changed):** moving LOX-1 and IL-6 out of the primary set changes counts in the README ("nine traits in 10 comparisons"), in the CI table and forest plot in `results/thesis_figures/`, and in the results chapter. Decide when we reach the results.

## 5.6. How would you actually compare them?

There are three different types of comparison, and they answer different research questions.

### Draft

The evaluation consists of three types of comparison, each tied to one of the research questions, and one separate comparison with a skin-ageing phenotype (Table 5.6). All of them are computed in the same 525 individuals, and all use the Spearman rank correlation between two scores as the basic measure (Section 5.8).

1. **Weighting methods on the same SNPs.** For each comparison, the GWAS-weighted, equal-weighted and biologically weighted versions of a domain score (Section 5.4) are each correlated with the same published score. The differences in correlation between the versions show whether the choice of weights changes the result. Because the three versions share their SNPs, any difference is due to the weights alone. This comparison addresses how scoring strategies influence the profiles compared with the conventional, GWAS-weighted approach.
2. **Agreement with published scores.** Each domain score is correlated with the published polygenic score for the same or a related trait (Section 5.7). Agreement indicates that the small, biologically selected set of SNPs captures part of the polygenic signal of a score built from up to several million variants. This comparison addresses whether functionally prioritised variants can be translated into trait-specific scores that reflect known genetic signal.
3. **Contributors and sensitivity.** The third type examines what drives the agreement found in the second, and how robust it is. The lead-SNP and top-k scores show whether agreement depends on one or a few loci, and the regional decomposition shows whether it arises in the regions shared with the published score (Section 5.5). The sensitivity analyses vary the biological increment and add the two plasma-protein comparisons, LOX-1 and IL-6. This comparison addresses the robustness of the profiles to alternative scoring and selection choices.

*Table 5.6. Comparison types.*

| Comparison | Question | Scores compared | Measure | Details |
|---|---|---|---|---|
| 1. Weighting methods | Does the choice of weights change agreement? | GWAS-weighted, equal-weighted and biologically weighted domain score, each against the same published score | Difference in ρ from the GWAS-weighted score, with paired bootstrap CI | 5.4, 5.8 |
| 2. Published scores | Does the domain score capture known polygenic signal? | Domain score against published score, 8 primary comparisons | ρ with 95 % CI | 5.7, 5.8 |
| 3. Contributors and sensitivity | Is agreement driven by a few loci or regions, and is it robust? | Lead-SNP and top-k scores; regional and remaining parts of the published score; biological increments 0–1.0; LOX-1 and IL-6 | ρ by number of SNPs, by region and by increment | 5.5, 5.8 |
| Perceived facial age | Do the domain SNPs carry signal for a skin-ageing phenotype? | Domain score weighted by perceived-age effects against a score from 177 genome-wide significant leads, with and without overlapping leads | ρ with 95 % CI | 5.3, 5.7.1 |

The comparison with perceived facial age differs from the other three in two ways. First, it uses a direct skin-ageing phenotype rather than a related trait: perceived facial age summarises visible ageing, whereas the published scores describe traits such as skin colour or C-reactive protein that are linked to only one domain. Second, both scores in this comparison are built from the same GWAS (Haworth et al., 2020). The domain score applies the perceived-age effects to the SNPs of one domain, and the comparison score applies them to the genome-wide significant leads. It is reported for the ranked candidates of Step 7, which also underlie the trait scores, and for the LD-clumped panel of Step 9. Because the two scores share their source, agreement after removing the overlapping leads is the more informative result.

### Notes for 5.6 (delete before submission)

- **Heading:** "How would you actually compare them?" is kept because you asked me to keep the headings. For submission I would rename it, for example "Comparison Framework". The guidance line under it can then go.
- **Research questions:** the three comparisons are matched to the three parts of paragraph 2 of "Research Questions and Hypotheses" in Master_Thesis_V3 (sufficient evidence and domains / translating variants into scores / influence of strategies and robustness). The first part, which traits have sufficient evidence, is answered by the candidate and panel counts rather than by a comparison. Check that the mapping fits how you want to answer the questions in the discussion.
- **Comparison order:** I kept your order (weighting methods, then published scores). Logically, 2 comes first because 1 compares the correlations that 2 produces. You could swap them; the table would only need renumbering.
- **Perceived age, three corrections in earlier sections:**
  - **5.1:** it said the "domain rankings" were compared with the perceived-age loci. In fact, domain scores weighted by perceived-age effects are compared with a score built from the leads.
  - **5.3:** it said overlapping leads were removed before the comparison. In fact, both versions are reported. Leads near a domain SNP whose LD could not be evaluated are also removed (`ld_unevaluable` in [pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py)).
  - **5.5:** the sentence now says the comparison was repeated after removal.
- **Step 7 and Step 9 panels:** the perceived-age comparison runs on both; the summary in `results/scores/perceived_age/summary.md` reports Step 7 as primary. The draft follows that.
- **Direction:** the Haworth phenotype is coded so that higher scores mean a younger appearance. 5.7.1 should say so, because it is the opposite of "perceived age".

## 5.7. Baseline Methods and Benchmarking

Identify the tools or reference approaches used for comparison and describe how you ensure comparisons are fair and reproducible.

### Draft

**Reference approaches.** Two kinds of reference were used. The external reference is a published polygenic score from the PGS Catalog for a trait related to each domain (Table 5.3). These scores were developed with established methods, such as penalised regression, LDpred and SBayesRC, from up to several million variants, and represent the conventional genome-wide approach to polygenic scoring. The internal references are the GWAS-weighted version of each domain score, which corresponds to conventional clumping-based weighting, and the lead-SNP and top-k scores derived from it (Section 5.5). Comparing the domain scores with both kinds of reference separates two questions: how much of an established score's signal the domain SNPs capture, and whether the biological weighting improves on conventional weighting of the same SNPs.

**Choice of benchmark traits.** No published polygenic score measures a biological domain directly. Each domain was therefore benchmarked against a score for a trait that reflects part of its biology (Table 5.7). The traits differ in how closely they reflect their domain. Skin colour and tanning are direct pigmentation phenotypes. C-reactive protein and IL-6 are standard circulating markers of systemic inflammation [ref]. Serum gamma-glutamyltransferase breaks down extracellular glutathione and is used as a marker of oxidative stress [ref]; LOX-1 is the receptor for oxidised LDL and is induced by oxidative stress [ref]. Actinic keratosis is a skin lesion caused by accumulated UV-induced DNA damage [ref], which makes it a plausible phenotype for genomic stability. The links for the remaining traits are weaker. No published score for an extracellular-matrix trait was found, so the actinic keratosis score was also used for the extracellular-matrix domain, on the grounds that chronic UV exposure also damages the dermal matrix [ref]. Aspartate aminotransferase has a mitochondrial isoenzyme, and grip strength depends on muscle energy metabolism and declines with age [ref]; both are indirect markers of mitochondrial function. Agreement for these weaker proxies is interpreted with corresponding caution.

*Table 5.7. Benchmark traits and their link to the domains.*

| Domain | Benchmark trait | Published score | Link to the domain |
|---|---|---|---|
| Pigmentation | Skin colour | PGS001897 | direct phenotype |
| Pigmentation | Ease of tanning | PGS001937 | direct phenotype |
| Oxidative stress | Gamma-glutamyltransferase | PGS004336 | marker: glutathione turnover |
| Inflammation | C-reactive protein | PGS004335 | marker: systemic inflammation |
| Genomic stability | Actinic keratosis | PGS020001 | phenotype of accumulated UV DNA damage |
| Extracellular matrix | Actinic keratosis | PGS020001 | indirect: chronic UV damage; no matrix-specific score found |
| Mitochondrial function | Aspartate aminotransferase | PGS004721 | indirect: mitochondrial isoenzyme |
| Mitochondrial function | Hand grip strength | PGS002143 | indirect: muscle energy metabolism |
| Oxidative stress (sensitivity) | LOX-1 | PGS000260 | marker: oxidised LDL receptor |
| Inflammation (sensitivity) | IL-6 | PGS000252 | marker: systemic inflammation |

The IL-6 score has a further feature that limits its interpretation: about half of its total absolute weight lies in the major histocompatibility complex on chromosome 6, although that region holds less than 1 % of its variants. Agreement with this score therefore depends largely on a single, highly polymorphic region.

**Fair comparison.** All scores in a comparison were computed under the same conditions:

- the same 525 individuals and the same GRCh38 reference genotypes;
- the same allele harmonisation and matching rules (Section 5.3), with every excluded published variant recorded with its reason;
- the same treatment of missing genotypes, replaced by twice the effect-allele frequency in the reference sample;
- the published weights unchanged, so that each published score is evaluated as distributed;
- the two scores oriented in the same direction before correlation (Section 5.3);
- the same agreement measure and the same interval methods for every comparison (Section 5.8).

The number of published variants matched and used is reported for every score, because a score that loses many variants in matching is a weaker reference.

**Reproducibility.** Each benchmark is run with a single command that takes the published scoring file and the finished domain scores as inputs. The SHA-256 hash of the scoring file and of every other input is recorded in the benchmark's manifest, and the run fails if the reference genotypes change during scoring. The per-variant matching audit and the per-person scores are written next to the agreement table, so that every correlation can be recomputed from the stored files.

### 5.7.1. Comparison with perceived facial age

#### Draft

The published scores describe traits related to the domains, not skin ageing itself. As a direct test against a skin-ageing phenotype, the domain SNPs were compared with the genome-wide significant loci for perceived facial age from Haworth et al. (2020). In that study, UK Biobank participants reported whether other people say they look younger than their age, about their age, or older. The phenotype was coded 1, 0.5 and 0 respectively, so higher values mean a younger appearance. Effects are reported as log odds per counted allele.

Two kinds of score were built from these summary statistics, both in the same 525 individuals:

- *A genome-wide comparison score* from the 177 lead variants (Section 5.3), weighted by their reported effects. Lead variants with a call rate below 0.98 in the reference sample would have been excluded, but all had a call rate of 1.0.
- *Domain scores* that apply the perceived-age effects to the SNPs of each domain. They were built with the same procedure as the trait scores (effect curation, eligibility, LD clumping and standardisation; Section 5.3), in GWAS-weighted, equal-weighted and biologically weighted versions.

The domain scores were built twice: from the ranked candidates of Step 7, which also underlie the trait scores and form the primary analysis, and from the LD-clumped panel of Step 9. Each domain score was compared with the genome-wide score by Spearman correlation, with the intervals described in Section 5.8.

Because both scores come from the same GWAS, a domain SNP that is itself a genome-wide lead, or is in LD with one, contributes to both scores, and agreement follows partly by construction. Each comparison was therefore repeated with a comparison score from which the leads overlapping the domain's SNPs had been removed (Section 5.3). Agreement that remains after this removal indicates that the domain SNPs carry perceived-age signal beyond the genome-wide significant loci. Domains to which no candidate was assigned could not be compared and are reported as such.

### Notes for 5.7 and 5.7.1 (delete before submission)

- **[ref] placeholders, one per proxy link:**
  - **CRP and IL-6** as inflammation markers.
  - **GGT** as an oxidative-stress marker. Lee et al. (2004), *Free Radic Res*, is the usual citation; please check it.
  - **LOX-1** and oxidised LDL.
  - **Actinic keratosis** and UV DNA damage.
  - **UV damage to the dermal matrix** (photoageing).
  - **AST** mitochondrial isoenzyme (GOT2).
  - **Grip strength** and mitochondrial function or ageing.

  I have not added specific papers, because I can't check them from here.
- **"No published score for an extracellular-matrix trait was found":** this is my wording of the reason the AK score was reused. Please confirm that you searched the PGS Catalog for an ECM trait. If you didn't, write instead that the AK score was reused because it reflects chronic UV damage.
- **IL-6 and the MHC: checked.**
  - The used variants in `results/scores/il6/benchmarks/PGS000252/variant_audit.tsv.gz` include 3,307 of 411,965 inside the GRCh38 MHC (chr6:28.51–33.48 Mb). Together they carry 49.7 % of the total absolute weight, and the 10 largest weights are all there.
  - "Absolute weight" is a rough measure of influence, because it ignores allele frequency and LD. Use "about half" as in the draft.
- **Corrections to 5.3, found while drafting 5.7:**
  - **Matching for three scores:** AK, AST and grip are matched by position and allele pair, not by rsID. An rsID is not required for them, but it must agree when present (`_match_position_batch` in [pipeline/pgs001897_benchmark.py](../pipeline/pgs001897_benchmark.py)).
  - **Direction:** for skin colour and tanning, the *domain* score is reversed. For grip, *both* are reversed, so that higher means weaker grip. The old text said only the published grip score was inverted.
  - **Two further rules now stated:** the inferred other allele, and the exclusion of variants with no observed reference genotype.
- **Perceived age, call rate: checked.** Every one of the 4,409 variants evaluated in the perceived-age audit has a call rate of 1.0, so the 0.98 threshold removed nothing. The draft says so.
- **Fair comparison, unequal score sizes:** a published score with a million variants is compared with domain scores of 2 to 40 SNPs. This is part of the design, not a fairness problem, but the discussion should come back to it.
- **The [method] placeholder for Jung 2024 (Table 5.3)** also affects the first paragraph here, which lists "penalised regression, LDpred and SBayesRC".

## 5.8. Evaluation Metrics and Statistical Analyses

Define the performance measures and statistical tests used. Explain uncertainty estimates, significance thresholds, and multiple-testing corrections where applicable.

### Draft

**Agreement measure.** Agreement between two scores was measured by Spearman's rank correlation coefficient ρ across the 525 individuals, computed as the Pearson correlation of the ranks, with tied values given their average rank. A rank correlation was chosen for three reasons:

- the scores compared are on different scales: log odds, standardised protein levels and untransformed effect sizes;
- scores built from few SNPs take few distinct values and are not normally distributed;
- the question is whether two scores order individuals in the same way, not whether they are linearly related.

Because ρ depends only on ranks, it is unaffected by the standardisation of the scores (Section 5.3).

**Confidence intervals for ρ.** The primary 95 % confidence interval was computed on the Fisher z scale with the variance proposed by Bonett and Wright (2000) for Spearman's ρ:

  z = atanh(ρ),  SE = √[(1 + ρ²/2)/(n − 3)],  CI = tanh(z ± 1.96 × SE),

with n = 525. This variance is slightly larger than the Pearson variance 1/(n − 3), which gives intervals that are too narrow for rank correlations. As a check that makes no distributional assumption, a percentile bootstrap interval was also computed: individuals were resampled with replacement 10,000 times, each resample was ranked again, and the 2.5th and 97.5th percentiles of the resampled ρ formed the interval.

**Differences between weighting methods.** The GWAS-weighted, equal-weighted and biologically weighted scores are compared with the same published score in the same individuals, so their correlations are dependent, and comparing their separate intervals would be misleading. The difference Δρ = ρ(method) − ρ(GWAS-weighted) was therefore estimated with a paired bootstrap: each resample used the same individuals for all three methods, and Δρ was computed within the resample. The 2.5th and 97.5th percentiles of the 10,000 differences formed the 95 % interval. Where every SNP of a domain score has the same number of supported evidence layers, the biological weights are a constant multiple of the GWAS weights, so the standardised scores are identical and Δρ is 0 by construction.

All bootstrap analyses used the seed 20261207, with a new generator for each comparison (Section 5.5). Before any interval was calculated, every ρ was recomputed from the stored per-person scores and checked against the value reported by the pipeline.

**Follow-up measures.** The analyses of comparison type 3 (Section 5.6) use the same measure and intervals:

- *Top-k scores:* ρ for the scores built from the k strongest SNPs, with Fisher-z intervals, and the difference between the full score and the lead-SNP score with a paired bootstrap interval. The fraction of the full ρ already reached by the lead SNP shows how much the remaining SNPs add.
- *Regional decomposition:* ρ of the GWAS-weighted domain score with the regional part and with the remainder of the published score, with Fisher-z intervals, at windows of 500 kb and 1 Mb.
- *Biological increment:* ρ of the biologically weighted score at increments of 0, 0.10, 0.25, 0.50 and 1.0, with Fisher-z intervals, and its difference from the GWAS-weighted score with a paired bootstrap interval.
- *Perceived facial age:* ρ with Fisher-z and bootstrap intervals for each domain, weighting method and panel, before and after removing the overlapping leads, and the paired difference between the biological and GWAS-weighted scores.

**Precision and interpretation.** With n = 525, the half-width of a 95 % interval around ρ = 0 is about 0.086, so correlations smaller than about 0.09 in absolute value cannot be distinguished from zero in a single comparison. The analysis is exploratory. Results are reported as estimates with 95 % intervals, and the interpretation rests on the size of ρ and the width of its interval rather than on a significance threshold. No p-values are reported, and no correction for multiple comparisons was applied. A reader who wants a family-wise view of the eight primary comparisons can apply a Bonferroni-adjusted level of 0.05/8, which corresponds to a 99.4 % interval and widens each interval by about 40 %. Interval bounds are reported to three decimals. A bound that rounds to zero at that precision is described as touching zero, not as excluding it.

**Assumptions.** Both interval methods treat the 525 individuals as independent observations. They come from five European populations (CEU, FIN, GBR, IBS and TSI), and founder status does not guarantee that they are unrelated (Section 5.3). Population structure could therefore raise the agreement between two scores and make the intervals slightly too narrow. The intervals also reflect only the sampling of individuals: they do not include the uncertainty of the GWAS effect estimates or of the published weights.

### Notes for 5.8 (delete before submission)

- **Sources:**
  - Formulas and checks: [scripts/thesis_figures.py](../scripts/thesis_figures.py) and [docs/benchmark_confidence_intervals.md](../docs/benchmark_confidence_intervals.md).
  - Follow-up measures: [scripts/scoring_comparison.py](../scripts/scoring_comparison.py), [scripts/regional_overlap.py](../scripts/regional_overlap.py), [scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py) and [pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py).
- **PROPOSAL, please confirm:** the "touching zero" rule is new. Your earlier note asked whether to state a rule for borderline intervals, so I wrote one: report to three decimals; a bound that rounds to 0.000 "touches zero". This fits the tanning and skin-colour intervals at increment 0.5, which have a bound within 0.0003 of zero. Change or drop it as you like.
- **Precision figure:** 1.96 × √(1/522) = 0.0858 at ρ = 0, using the Bonett–Wright SE.
- **Bonferroni sentence:** 0.05/8 gives z = 2.73 instead of 1.96, so each interval is about 40 % wider. It is offered as a reading aid, not applied. [docs/benchmark_confidence_intervals.md](../docs/benchmark_confidence_intervals.md) still says "10 comparisons … 99.5 %", which assumes LOX-1 and IL-6 are in the primary set. Not changed.
- **Fresh generator, what it means:** each comparison creates `np.random.default_rng(20261207)` again. As a result, all comparisons use the same resampled individuals. That is legitimate and makes the results independent of order, but if an examiner asks, it means the bootstrap draws are shared across comparisons, not independent.
- **ECM Δρ = 0 by construction** applies to actinic keratosis in the extracellular-matrix domain: both of its SNPs have the same evidence count. The draft states the general rule; the results chapter can name the case.
- **Bonett & Wright (2000), Psychometrika 65:23–28:** please check the citation.

## 5.9. Ethics, Data Access, and Reproducibility

Describe relevant approvals, privacy protections, access restrictions, and licences. Explain how code, data, parameters, and software environments are recorded or shared.

### Draft

**Ethics and privacy.** The study used only publicly available GWAS summary statistics, published polygenic scores, public annotation resources and the open-access 1000 Genomes genotype data. No individual-level data were collected, no phenotype data on individuals were used, and no ethics approval was required. The 1000 Genomes participants consented to the open release of their genotypes for research (The 1000 Genomes Project Consortium, 2015). Their samples appear in this study only under their public sample identifiers, and the per-person scores computed for them carry no phenotypic or health information.

**Data access and terms of use.** All resources were obtained from their public distribution points and used under the providers' terms of use, which require citation of the source (Table 5.1). Published polygenic scores were used under the licence stated for each score in the PGS Catalog. Summary statistics from deCODE, FinnGen, SCALLOP and Haworth et al. (2020) were used under the release terms of each provider. The raw files are not included in the code repository, mainly because of their size, and can be obtained from their sources (Section 5.9.1).

**Recorded for reproducibility.** The analysis was designed so that every result can be traced to the exact inputs and parameters that produced it:

- *Manifests.* From LD clumping (Step 8) onwards, every step, every benchmark and every follow-up analysis writes a manifest that records the SHA-256 hash of each input and output file, the parameters used and the external commands run. The ranked candidate table produced by Steps 1 to 7 is sealed by its hash in Step 8 and checked again by the scoring steps, so a score cannot silently be combined with a ranking from a different run. The manifests also record local file paths, which are specific to the machine used; the hashes, not the paths, identify the inputs.
- *Fixed parameters and seeds.* Thresholds and weights are defined in the pipeline's configuration module, in the per-trait settings files and as named constants in the code, never entered by hand. All random resampling uses the fixed seed 20261207 (Section 5.8).
- *Exclusion audits.* Every excluded candidate, variant or sample is recorded with its reason (Section 5.3).
- *Software.* The analysis ran on Python 3.13.7 with PLINK v2.0.0-a.7.10 (Chang et al., 2015). Python dependencies are specified as version ranges, for example pandas ≥ 2.0 and < 3.0; no lock file of exact versions was kept.
- *Tests.* The code is covered by 433 automated tests on small synthetic data, which run on Python 3.10, 3.11 and 3.12 at every change. Tests that need PLINK are skipped where it is not installed, as in the automated runs.
- *Corrections.* Errors found during development, the affected steps and the effect of each correction are listed in Appendix X (Section 5.3).

How the manifests, checks and tests are implemented is described in Chapter 6.

### 5.9.1. Data and code availability

#### Draft

The code, configuration files and results are available at https://github.com/michelepfister/skin-ageing-polygenic-scores under the MIT licence. The version used for this thesis is [release tag or commit, and DOI if archived].

The repository includes:

- the pipeline and analysis code, with the tests and their synthetic data;
- the per-trait settings and the curated effect extracts used for the trait scores;
- the result tables of every step, including the per-person scores of the 525 reference individuals, the benchmark agreement tables, and the figures;
- the manifests and exclusion audits;
- the list of reference samples and the script that builds the reference panel from the public 1000 Genomes files, with the expected hashes of its output.

The following inputs are not redistributed, because of their size or their terms of use: the GWAS Catalog associations, the Human Protein Atlas expression table, the GTEx eQTL files, the deCODE pQTL files, the Reactome mapping file, the 1000 Genomes genotypes, the published scoring files, and the perceived-age summary statistics. Each can be obtained from the source given in Table 5.1, and the expected SHA-256 hash of each file is recorded in the manifests, so that a downloaded copy can be checked before use. PubMed counts and UniProt mappings are retrieved at run time; the values used are stored in the results.

### Notes for 5.9 and 5.9.1 (delete before submission)

- **MUST resolve before submission: private repository.** Examiners can't open a private repository. Make it public, or give the examiners access, and adjust the first sentence of 5.9.1. A release tag, ideally archived on Zenodo for a DOI, fills the [release tag] placeholder. The current head of this branch is not a good choice, because it contains draft notes.
- **No LICENSE file:** MIT is declared only in [pyproject.toml](../pyproject.toml), and the repository has no `LICENSE` file. GitHub and most readers look for the file, so add one before you make the repository public. I haven't added it.
- **Ethics sentence:** your answer was "not that I know of". The draft states it plainly; please confirm with your supervisor. The sentence about per-person scores is new. They are stored in the repository (36 `individual_scores.tsv` files) under the public 1000 Genomes sample IDs. 1000 Genomes consent permits this, but your supervisor may want to know.
- **1000 Genomes citation:** the consent sentence cites the 2015 phase 3 paper; Byrska-Bishop et al. (2022) is the high-coverage data you used (5.2). Cite both, or only Byrska-Bishop if you prefer.
- **Terms of use, deliberately general:** I haven't checked each provider's exact licence, so the draft says "release terms of each provider" and "the licence stated for each score". The old bullet's list (GWAS Catalog / Reactome / HPA "open with citation", GTEx "open access", PGS Catalog "varies per score") is plausible, but I haven't verified it. If Table 5.1 gets a licence column, that is the place for it.
- **Three draft sentences already corrected, so you don't need to act:**
  - **Redistribution:** I first wrote that no provider's terms allow redistribution. Several sources are CC0 or CC BY, so the draft now says the files are left out mainly because of their size.
  - **Manifests:** Steps 1–7 write no manifest; the first is Step 8's, which seals the Step 7 table by its hash. Steps 11 and 12 check that hash again. I changed "every step" to "from LD clumping onwards" here and in 5.1, and narrowed the same claim in 5.5. Step 9 records its input hash in its report rather than in a manifest.
  - **Parameters:** they live in `config.py`, in the per-trait JSON settings and in named constants such as `BIOLOGICAL_INCREMENT` and `TOP_K`, not in "a single configuration file".
- **PLINK in CI:** CI installs only the Python dependencies, so the PLINK tests are skipped there. The draft says so.
- **Figures:** PDFs are git-ignored (`*.pdf`), so only the PNG figures are in the repository. The draft says "the figures", which is true for the PNGs.

