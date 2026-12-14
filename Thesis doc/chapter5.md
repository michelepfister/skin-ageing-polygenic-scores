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

The primary benchmark set comprises eight comparisons covering seven traits, with one score evaluated in two domains. Two further comparisons, for the plasma proteins LOX-1 and IL-6, are reported as a sensitivity analysis because their discovery GWAS and published scores derive from the same study. Separately, the domain rankings were compared with genome-wide significant loci for perceived facial age (Section 5.7.1). The biological interpretation draws on the domain composition of the panel, the evidence layers supporting the retained SNPs, and the loci and regions that drive agreement with the published scores.

The workflow is implemented as a step-wise Python pipeline, described in Chapter 6. Every step records the hashes of its inputs and outputs, so each result can be traced to the exact data and parameters that produced it.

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

- it lacked a harmonised position or an rsID;
- it was not autosomal;
- its alleles were invalid or identical;
- it was a palindromic single-nucleotide variant;
- its weight was not a finite number.

Single-nucleotide variants were matched to the reference panel by rsID and harmonised position, allowing for the opposite strand. Insertions and deletions required an exact match of position and allele sequence. Published variants matching more than one panel record, or mapping to the same panel record as another published variant, were excluded. Scores with several million variants were processed one chromosome at a time; this changes only memory use, not the result. For the two scores whose weight type the PGS Catalog lists as "not reported" (LOX-1 and IL-6), the weights were used as published. Before any comparison, the direction of each published score was aligned with that of the corresponding trait score. For hand grip strength the published direction is the reverse of the study direction, and it was inverted.

**Perceived facial age.** From the Haworth et al. (2020) summary statistics, variants with p < 5 × 10⁻⁸ and an imputation quality (INFO) of at least 0.8 were selected. This is the conventional genome-wide significance level (Pe'er et al., 2008) and a common threshold for well-imputed variants. Unlike the Catalog-derived candidates, these variants have no prior inclusion threshold, so one had to be set explicitly.

The selected variants were mapped from GRCh37 to GRCh38 with the UCSC hg19-to-hg38 chain and harmonised against the reference panel as described above. They were then clumped at r² ≥ 0.20 within 500 kb, in order of p-value, to give one lead variant per locus. Leads overlapping a domain SNP were removed before the comparison, to avoid circularity. A lead counted as overlapping if it was the same SNP as a domain SNP, or lay within 500 kb of one with r² ≥ 0.20.

### Notes for 5.3 (delete before submission)

- **Counts belong in Results, not here.** For reference:
  - Step 8: of 267 candidates, 237 were matched to the reference panel; 18 were missing, 12 ambiguous and 7 unevaluable. 141 SNPs were retained and 89 clumped.
  - 15 candidates and 11 panel SNPs have p > 5e-8.
  - Perceived age: 9,851,866 source rows, of which 5,395 passed p and INFO; these gave 177 leads.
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
- **Decided (your answer):** LOX-1 and IL-6 move to a sensitivity table, with a brief mention in the main text. Their discovery data are shared with the published scores and could inflate agreement.
  - The primary comparison set is then 8 comparisons on 7 traits: skin colour, tanning, GGT, CRP, actinic keratosis (genomic stability and ECM), AST and grip strength.
- **FLAG (follow-on, later):** this changes counts elsewhere: the README ("nine traits in 10 comparisons"), the CI table and forest plot in `results/thesis_figures/`, and the results chapter. Nothing has been changed yet; decide when we reach the results.

## 5.6. How would you actually compare them?

There are three different types of comparison, and they answer different research questions.

- **FLAG:** this heading reads like a working note rather than a thesis heading. Suggested title: "Comparison Framework" or "Comparison Types and Research Questions".
- **Decided (your answer): the three comparison types.** For each, state the research question it answers:
  1. **Weighting methods on the same SNPs:** weighted, equal and biological scores, compared by Δρ with a paired bootstrap. Question: does biological weighting change the profile?
  2. **Agreement with published scores:** each score against the published PGS for the same or a proxy trait. Question: does the panel capture known polygenic signal?
  3. **Contributors and sensitivity:**
     - Which SNPs and regions drive agreement: lead SNP and top-k ([scripts/scoring_comparison.py](../scripts/scoring_comparison.py)), regional overlap at ±500 kb and ±1 Mb ([scripts/regional_overlap.py](../scripts/regional_overlap.py)).
     - How sensitive the findings are to analysis choices: the biological increment ([scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py)) and the LOX-1/IL-6 sensitivity table.
     - Question: is agreement driven by a few loci, and is it robust? This matches sub-question 3 in Master_Thesis_V3.
- **Decided:** the perceived-age comparison is described separately. I suggest a short subsection of its own after 5.7 (for example "5.7.1 Comparison with perceived facial age") so that it does not blur the three types.
- **Suggestion:** keep 5.6 as a short overview (one paragraph and a table: comparison → question → method → where detailed). 5.7 and 5.8 then hold the details, and nothing is repeated.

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
- **FLAG:** the module name `pgs001897_benchmark.py` dates from when there was a single benchmark. It now runs all nine scores. In the text, describe it as the "benchmark module", or consider renaming it later in code (not part of this edit).
- **FLAG:** IL-6 (PGS000252) is dominated by the HLA region. Mention this, because it limits how far the IL-6 comparison can be interpreted.
- **Your question: does chapter 5 need the proxy rationale?**
  - **Yes, keep it.** For most domains the agreement only means something if the proxy plausibly reflects that domain's biology. An examiner will ask why grip strength stands for mitochondrial function. One sentence per proxy is enough, ideally with a citation:
    - AST and grip strength for mitochondrial function.
    - GGT and LOX-1 for oxidative stress.
    - Actinic keratosis for genomic stability, and reused for ECM because no ECM-specific score was found.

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
- **Decided (your answer):** the analysis is exploratory. Report ρ with 95 % CIs and no multiplicity correction, and say so explicitly. Interpret effect sizes and interval widths, not "significant/non-significant". The 8 primary comparisons (after moving LOX-1 and IL-6) are the set the reader should focus on.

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
  - Dependency version ranges ([requirements.txt](../requirements.txt), [requirements-dev.txt](../requirements-dev.txt)), for example `pandas>=2.0,<3.0`. There is no lock file. (Corrected: my first version said "pinned".)
  - Python ≥ 3.10 (run on 3.13.7) and PLINK v2.0.0-a.7.10 (29 Sep 2026).
  - 433 pytest tests, with CI on Python 3.10–3.12.
  - The correction log ([docs/corrections.md](../docs/corrections.md)).
- **FLAG (overlap):** chapter 6 (System Design and Implementation) also covers the manifests, tests and CI. Keep 5.9 to what was recorded and point to chapter 6 for how.
- **FLAG:** the manifests contain absolute local paths. You chose to leave them, so mention that they are machine-specific and that the hashes, not the paths, identify the inputs.
- **Decided (your answer):** no approval is required as far as you know. Write one sentence: only publicly available summary statistics and open-access 1000 Genomes data were used, no individual-level data were collected, and no ethics approval was required. It is worth confirming this sentence with your supervisor.

### 5.9.1. Data and code availability

- **Cover:** the repository URL, the MIT licence ([pyproject.toml](../pyproject.toml)), and a frozen release tag or commit for the thesis version (currently main at `e18e89f`). Suggestion: tag a release and archive it on Zenodo for a DOI.
- **Cover:** what is not redistributed: the GWAS Catalog, GTEx, deCODE, 1000 Genomes, published PGS (`published_PGS/**/*.gz`) and perceived-age raw files. For each, give the source URL and the expected SHA-256 from the manifests.
- **Cover:** what is included: the curated effect tables (`data/*/*_effects.tsv`), the settings JSON files, the result tables and the figures.
- **Decided (your answer):** the repository to cite is https://github.com/michelepfister/skin-ageing-polygenic-scores. It is currently private.
- **FLAG:** examiners can't open a private repository. Before submission, either make it public or give the examiners access, and say which in this section. A release tag for the thesis version, ideally archived on Zenodo, makes the citation stable either way.
