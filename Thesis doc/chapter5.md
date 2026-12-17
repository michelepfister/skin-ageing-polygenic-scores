# 5. Materials and Methods

> **Review status, updated 16 December 2026 (delete before submission).** Sections 5.1–5.9.1 have been revised against the code and the saved results. The notes after each section are grouped the same way: references to check, facts still to verify, open decisions, draft text to fix, and material for the Results or Discussion chapters. A short "Resolved" line records what earlier notes asked for and is now done. Bibliographic details and DOIs were looked up in Crossref, the PGS Catalog API or PubMed on 16 December 2026. This confirms that the reference exists and is cited correctly. It does not confirm that the paper supports the sentence it is cited for, which still needs a check where noted.
>
> **Open across the whole chapter**
>
> - **Decisions before submission:**
>   - ethics approval or exemption (5.9, supervisor);
>   - repository access, licence file, and thesis release tag or commit with DOI (5.9.1);
>   - whether the derived extracts may be redistributed (5.9).
> - **Appendices still to build:**
>   - Appendix X, the corrections (5.3, 5.9), from [docs/corrections.md](../docs/corrections.md);
>   - Appendix Y, the domain gene lists, keywords, PubMed terms and Reactome IDs (5.4), from [pipeline/config.py](../pipeline/config.py).
> - **Primary and sensitivity split:** 8 comparisons on 7 traits, plus LOX-1 and IL-6. The split exists only in the thesis text. The README, `results/thesis_figures/benchmark_summary_ci.tsv` and the forest plot still treat all ten alike. Decide when writing the Results chapter.
> - **"Haworth" naming:** the publication is Roberts et al. (2020), and Haworth (2020) is the deposited dataset. The README, pipeline docstrings and the analysis ID `haworth_32339537` still say "Haworth".
> - **Repository documents out of date (not edited):**
>   - README: perceived age said to need the hg38ToHg19 chain, the "Haworth et al. (2020)" wording, and "nine traits in 10 comparisons";
>   - [docs/biological_prioritization.md](../docs/biological_prioritization.md): pQTL said to cover only GSTs, GSR, GSS, APOE and APOC1;
>   - [docs/benchmark_confidence_intervals.md](../docs/benchmark_confidence_intervals.md): bootstrap "no distributional assumption", the Bonferroni 99.5 % proposal, and "differ by at most 0.006" where the current value is 0.0062;
>   - the [scripts/regional_overlap.py](../scripts/regional_overlap.py) docstring: "independent loci are expected to be uncorrelated".
> - **Bibliography:**
>   - Not yet compiled. Each section's notes list its references with DOIs.
>   - Choose one convention for online-first versus issue year: Sollis 2023, Milacic 2024, UniProt Consortium 2025, Siegel 2017, and Efron & Tibshirani 1993 versus the 1994 reprint.
>   - Choi & O'Reilly (2019) is no longer cited in chapter 5.
>
> **Resolved:**
>
> - Figure 5.1 is drawn and placed after the 5.1 text. The SVG and PNG files and the caption are in `Thesis doc/figures/`; the PDF export is not tracked because of the `*.pdf` ignore rule.
> - Chapter 6 has been revised (16 December 2026). The three inaccuracies found during this review are corrected there: the scope of PLINK 2 (6.2), the variant matching in Step 11 (6.4) and the LD computation (6.5).

## 5.1. Overall Study Design

This study used an exploratory, comparative in silico design based on public GWAS summary statistics, functional annotation resources and a public genotype reference panel. No independent phenotyped sample was available, so predictive performance was not estimated. Instead, the study examined how biologically prioritised variant sets translate into domain-specific polygenic scores and how these scores relate to established polygenic scores (PGS) for related traits.

The analyses covered eight domains of skin ageing: genomic stability, mitochondrial function, cellular senescence, inflammation, oxidative stress, barrier and epidermal maintenance, extracellular matrix (ECM) and pigmentation. Each domain was defined by a gene list and trait keywords (Section 5.4). Domains without candidates were retained and reported as empty. The workflow had three stages (Figure 5.1).

**Stage 1: candidate selection and biological prioritisation.** Single-nucleotide polymorphisms (SNPs) were selected from GWAS Catalog associations that combined a domain gene with a matching trait. Each candidate was annotated with five evidence layers: skin expression, expression and protein quantitative trait loci (eQTL and pQTL), literature and pathways. The candidates were then ranked within their domain by a combined priority score (Sections 5.2–5.4).

**Stage 2: candidate panel and trait scores.**

- *Domain candidate panel:* within each domain, linkage disequilibrium (LD) clumping retained the higher-ranked of two correlated candidates (Section 5.3).
- *Trait-specific polygenic scores:* for each benchmark trait, effect sizes from a discovery GWAS were assigned to the ranked candidates. The variants were harmonised, quality-checked and clumped again within each trait and domain. Scores were calculated with GWAS, equal and biologically up-weighted weights and standardised (Sections 5.3 and 5.4).

Because the scores start from the full ranking, they can include SNPs outside the panel, for example where a panel SNP lacks an effect estimate. LD and all scores were computed in the 525 European-ancestry founders of the 1000 Genomes Project (Section 5.2).

**Stage 3: evaluation of score agreement** (Sections 5.5–5.7). The weighting schemes were compared on identical SNPs and samples, and each score was compared with a published PGS for the same or a related trait. The agreement was then decomposed by SNP and region, and its sensitivity to analysis choices was tested. Eight comparisons on seven traits formed the primary set. LOX-1 and IL-6 were treated as sensitivity comparisons, because their discovery GWAS and published scores come from the same study (Section 5.5). Agreement indicates a shared genetic signal, not predictive performance or a validated domain assignment. A separate analysis compared domain scores with a score for perceived facial age (Section 5.7.1).

The workflow was implemented as a step-wise Python pipeline (Chapter 6) that records input checksums and parameters (Section 5.9).

![Figure 5.1. Overall study workflow](figures/Figure_5_1_Study_workflow.png)

*Figure 5.1. Overall study workflow. Each trait-specific score applies its own variant eligibility and linkage disequilibrium (LD) clumping, so it can include variants outside the Step 9 candidate panel. Dashed arrows indicate the shared 1000 Genomes reference genotypes; all scores, including those in Stage 3, are calculated in the same 525 founders. PGS, polygenic score.*

### Notes for 5.1 (delete before submission)

- **References:** none in the 5.1 draft. The resources are cited where they are described in 5.2.
- **Open:**

  - Check that the scope list in Master_Thesis_V3.docx names all eight domains.
  - Its outline still lacks 5.6 Comparison Framework.
- **Draft text, optional:**

  - "From LD clumping onwards, the steps record the checksums of their key input files" is correct.
  - Step 1 also records the checksum of the GWAS Catalog file (Table 5.11), and 5.9 says so. Mention it here only if you want 5.1 to be complete.
- **For the Results chapter:** the counts below stay out of Methods.

  | Domain                        | Step 1 candidates | Panel SNPs | Benchmark traits             |
  | ----------------------------- | ----------------- | ---------- | ---------------------------- |
  | Genomic stability             | 101               | 51         | Actinic keratosis            |
  | Pigmentation                  | 80                | 41         | Skin colour, ease of tanning |
  | Oxidative stress              | 39                | 20         | GGT (LOX-1 in sensitivity)   |
  | Inflammation                  | 28                | 16         | CRP (IL-6 in sensitivity)    |
  | Mitochondrial function        | 15                | 10         | AST, hand grip strength      |
  | ECM                           | 4                 | 3          | Actinic keratosis            |
  | Cellular senescence           | 0                 | 0          | –                           |
  | Barrier/epidermal maintenance | 0                 | 0          | –                           |
- **Resolved:** the resource citations are in 5.2. Figure 5.1 is drawn and placed after the 5.1 text, with the caption from `Thesis doc/figures/Figure_5_1_caption.txt`. On 17 December its labels were aligned with the text: the stage titles match the 5.1 headings, the weightings are named as in the text, the reference box gives the 525 founders, and the panel branch is drawn on the left, as in Figure 6.1.

## 5.2. Datasets, Sources, and Selection Criteria

All data were public summary-level or open-access genotype data (Table 5.1). Release versions and download dates were not recorded for most resources. Filtering and quality control are described in Section 5.3, and the use of each resource as evidence in Section 5.4.

*Table 5.1. Data resources used in this study.*

| Data resource                                                 | Version or release                 | Genome build     | Purpose in the study                                   | Reference                        |
| ------------------------------------------------------------- | ---------------------------------- | ---------------- | ------------------------------------------------------ | -------------------------------- |
| NHGRI-EBI GWAS Catalog, full associations file (format v1.0)  | Not recorded                       | GRCh38           | Candidate selection; study context for effect curation | Sollis et al. (2023)             |
| Human Protein Atlas, RNA GTEx tissue gene data                | Not recorded                       | –               | Skin expression evidence                               | Uhlén et al. (2015)             |
| GTEx eQTL variant–gene pairs and eGene tables, three tissues | v10                                | GRCh38           | eQTL evidence                                          | GTEx Consortium (2020)           |
| deCODE plasma pQTL summary statistics, 33 proteins            | Not recorded                       | GRCh38           | pQTL evidence                                          | Ferkingstad et al. (2021)        |
| PubMed (NCBI E-utilities)                                     | Queried at run time                | –               | Literature evidence                                    | Sayers (2010)                    |
| UniProt REST API                                              | Queried at run time                | –               | Gene symbol to UniProt mapping                         | UniProt Consortium (2025)        |
| Reactome UniProt2Reactome_All_Levels                          | Not recorded                       | –               | Pathway evidence                                       | Milacic et al. (2024)            |
| 1000 Genomes high-coverage collection, PLINK 2 files          | Upstream release not authenticated | GRCh38           | LD reference, allele frequencies, scoring sample       | Byrska-Bishop et al. (2022)      |
| Discovery GWAS, nine traits                                   | Table 5.2                          | GRCh37 or GRCh38 | Effect sizes for trait-specific scores                 | Table 5.2                        |
| PGS Catalog harmonised scoring files, nine scores             | Format 2.0                         | GRCh38           | Benchmark scores                                       | Lambert et al. (2021); Table 5.3 |
| Perceived-age GWAS (University of Bristol repository)         | Not recorded                       | GRCh37           | Perceived-age comparison                               | Roberts et al. (2020)            |
| UCSC liftOver chains, hg19ToHg38 and hg38ToHg19               | Not recorded                       | GRCh37/38        | Coordinate mapping                                     | Hinrichs et al. (2006)           |

**Variant–trait associations.** The GWAS Catalog file contained 1,142,122 associations from 6,787 publications. The Catalog includes associations with p < 1 × 10⁻⁵ (Sollis et al., 2023); no further p-value threshold was applied. An association was selected when its gene belonged to a domain gene list and its trait matched one of the domain's keywords (Sections 5.3 and 5.4).

**Functional annotation.** Six resources supplied the five evidence layers (Section 5.4):

- *Skin expression:* nTPM values for 20,162 genes in 36 tissues from the Human Protein Atlas (Uhlén et al., 2015).
- *eQTL:* GTEx v10 significant variant–gene pairs and eGenes for sun-exposed and non-sun-exposed skin and cultured fibroblasts (GTEx Consortium, 2020).
- *pQTL:* plasma pQTLs for 33 proteins from deCODE, which measured 4,907 aptamers in 35,559 Icelanders (Ferkingstad et al., 2021).
- *Literature:* gene-level PubMed publication counts (Sayers, 2010).
- *Pathways:* Reactome membership at all hierarchy levels (Milacic et al., 2024), with gene symbols mapped to UniProt accessions (UniProt Consortium, 2025).

**Reference panel.** LD, allele frequencies and all scores were computed in the 1000 Genomes high-coverage collection, which comprises 3,202 individuals sequenced to 30× on GRCh38 (Byrska-Bishop et al., 2022). Of its 633 European individuals (CEU 179, FIN 99, GBR 91, IBS 157, TSI 107), the 525 pedigree founders were used. Founder status removes recorded parent–offspring pairs but does not guarantee unrelatedness (Section 5.3). The panel was not filtered when prepared. Because the download could not be checked against an upstream checksum, the prepared files are identified by their own checksums (Section 5.9).

**Discovery GWAS.** Each trait-specific score used signed per-allele effects from one discovery GWAS that reported the effect allele, the other allele and the effect estimate (Table 5.2). For actinic keratosis and aspartate aminotransferase, the first analysis considered lacked signed estimates, so another analysis of the same trait was used. The sources were GWAS Catalog harmonised files (CRP, GGT, AST, grip strength), study releases (FinnGen R12 for actinic keratosis, Kurki et al., 2023; SCALLOP for IL-6 and LOX-1) and supplementary tables (skin colour, tanning). Each trait's settings record the SHA-256 checksums of the source and of the extract used. Build differences were reconciled as described in Section 5.3. Some discovery cohorts differ in ancestry from the European reference: Iberian (skin colour, tanning), Finnish (actinic keratosis) and partly East Asian (AST). The consequences are considered in Section 5.5.

*Table 5.2. Discovery GWAS used to weight the trait-specific scores.*

| Trait                      | Domain                 | Study                            | Cohort and ancestry                                   | Sample size                    | Build  | Effect scale               |
| -------------------------- | ---------------------- | -------------------------------- | ----------------------------------------------------- | ------------------------------ | ------ | -------------------------- |
| Skin colour                | Pigmentation           | Farré et al. (2023)             | GCAT, Iberian                                         | 4,985                          | GRCh37 | Colour category (1–5)     |
| Ease of tanning            | Pigmentation           | Farré et al. (2023)             | GCAT, Iberian                                         | 4,973                          | GRCh37 | Tanning category (0–3)    |
| C-reactive protein         | Inflammation           | Said et al. (2022)               | UK Biobank and CHARGE, European                       | 575,531                        | GRCh38 | ln(mg/L)                   |
| IL-6 protein level†       | Inflammation           | Folkersen et al. (2020)          | SCALLOP CVD-I, European                               | Varies by SNP‡                | GRCh37 | Standardised NPX           |
| Gamma-glutamyltransferase  | Oxidative stress       | Pazoki et al. (2021)             | UK Biobank, European                                  | 437,194                        | GRCh38 | log10(U/L)                 |
| LOX-1 protein level†      | Oxidative stress       | Folkersen et al. (2020)          | SCALLOP CVD-I, European                               | Varies by SNP‡                | GRCh37 | Standardised NPX           |
| Actinic keratosis          | Genomic stability; ECM | FinnGen R12 (Kurki et al., 2023) | FinnGen, Finnish                                      | 15,597 cases, 482,972 controls | GRCh38 | log-odds                   |
| Aspartate aminotransferase | Mitochondrial function | Sakaue et al. (2021)             | UK Biobank and Biobank Japan, European and East Asian | 493,058                        | GRCh38 | Transformed AST            |
| Hand grip strength         | Mitochondrial function | Schoeler et al. (2025)           | UK Biobank, European                                  | 404,112                        | GRCh38 | Age-adjusted grip strength |

† Sensitivity analysis: the discovery GWAS also supplied the data for the benchmark score (Section 5.5).
‡ 21,758 participants overall; the sample size varies by protein and SNP (Folkersen et al., 2020).

**Published polygenic scores.** One harmonised GRCh38 scoring file per trait was taken from the PGS Catalog (Lambert et al., 2021; Table 5.3). The actinic keratosis score served both the genomic stability and the ECM domain. Benchmark choice is justified in Section 5.7, and sample overlap is considered in Section 5.5.

*Table 5.3. Published polygenic scores used as benchmarks.*

| PGS ID    | Trait                      | Publication               | Method               | Variants  | Weight type    |
| --------- | -------------------------- | ------------------------- | -------------------- | --------- | -------------- |
| PGS001897 | Skin colour                | Privé et al. (2022)      | Penalised regression | 15,817    | Beta           |
| PGS001937 | Ease of tanning            | Privé et al. (2022)      | Penalised regression | 16,197    | Beta           |
| PGS004335 | C-reactive protein         | Jung et al. (2024)        | LDpred2-inf, HapMap3 | 1,059,939 | Beta           |
| PGS000252 | IL-6 protein level†       | Folkersen et al. (2020)   | LDpred               | 552,426   | Not reported§ |
| PGS004336 | Gamma-glutamyltransferase  | Jung et al. (2024)        | LDpred2-inf, HapMap3 | 1,059,939 | Beta           |
| PGS000260 | LOX-1 protein level†      | Folkersen et al. (2020)   | LDpred               | 552,045   | Not reported§ |
| PGS020001 | Actinic keratosis          | Parasuraman et al. (2026) | SBayesRC             | 6,794,567 | Beta           |
| PGS004721 | Aspartate aminotransferase | Truong et al. (2024)      | PRSmixPlus           | 1,196,185 | Beta           |
| PGS002143 | Hand grip strength         | Privé et al. (2022)      | LDpred2              | 966,283   | Beta           |

† Sensitivity analysis (Section 5.5).
§ Not reported in the PGS Catalog; the numerical weights were used as published.

**Perceived facial age.** Summary statistics for self-reported perceived age came from a UK Biobank GWAS of 423,992 European-ancestry participants analysed with BOLT-LMM (Roberts et al., 2020), on GRCh37. The phenotype is described in Section 5.7.1.

### Notes for 5.2 (delete before submission)

- **References to check.** Details are from Crossref, the PGS Catalog API or PubMed.
  - Sollis et al. (2023). *Nucleic Acids Res* 51:D977–D985. https://doi.org/10.1093/nar/gkac1010 (online 2022)
  - Uhlén et al. (2015). *Science* 347. https://doi.org/10.1126/science.1260419
  - GTEx Consortium (2020). *Science* 369:1318–1330. https://doi.org/10.1126/science.aaz1776. This paper describes GTEx v8, but v10 was used. Check whether the GTEx Portal asks for a different citation for v10.
  - Ferkingstad et al. (2021). *Nat Genet* 53:1712–1721. https://doi.org/10.1038/s41588-021-00978-w
  - Sayers (2010). *A General Introduction to the E-utilities*. NCBI Bookshelf, no DOI. https://www.ncbi.nlm.nih.gov/books/NBK25497/
  - UniProt Consortium (2025). *Nucleic Acids Res* 53:D609–D617. https://doi.org/10.1093/nar/gkae1010
  - Milacic et al. (2024). *Nucleic Acids Res* 52:D672–D678. https://doi.org/10.1093/nar/gkad1025. The Reactome release used was not recorded; choose the Reactome paper that matches its date.
  - Byrska-Bishop et al. (2022). *Cell* 185:3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004
  - Lambert et al. (2021). *Nat Genet* 53:420–425. https://doi.org/10.1038/s41588-021-00783-5. The PGS Catalog now also asks users to cite Lambert et al. (2024), *Nat Genet* 56:1989–1994, https://doi.org/10.1038/s41588-024-01937-x.
  - Roberts et al. (2020). *J Invest Dermatol* 140:2380–2385. https://doi.org/10.1016/j.jid.2020.03.970
  - Hinrichs et al. (2006). *Nucleic Acids Res* 34:D590–D598. https://doi.org/10.1093/nar/gkj144
  - Farré et al. (2023). *Genes* 14:149. https://doi.org/10.3390/genes14010149 (PMID 36672889, as in [data/skin_colour_benchmark/README.md](../data/skin_colour_benchmark/README.md))
  - Said et al. (2022). *Nat Commun* 13. https://doi.org/10.1038/s41467-022-29650-5. An author correction also exists: https://doi.org/10.1038/s41467-022-31706-5
  - Folkersen et al. (2020). *Nat Metab* 2:1135–1148. https://doi.org/10.1038/s42255-020-00287-2
  - Pazoki et al. (2021). *Nat Commun* 12. https://doi.org/10.1038/s41467-021-22338-2
  - Kurki et al. (2023). *Nature* 613:508–518. https://doi.org/10.1038/s41586-022-05473-8
  - Sakaue et al. (2021). *Nat Genet* 53:1415–1424. https://doi.org/10.1038/s41588-021-00931-x
  - Schoeler et al. (2025). *Nat Commun* 16. https://doi.org/10.1038/s41467-025-59383-0
  - Privé et al. (2022). *Am J Hum Genet* 109:12–23. https://doi.org/10.1016/j.ajhg.2021.11.008
  - Jung et al. (2024). *Commun Biol* 7. https://doi.org/10.1038/s42003-024-05874-7. The PGS Catalog lists the method as LDpred2, which matches Table 5.3.
  - Parasuraman et al. (2026). *Am J Transplant*. https://doi.org/10.1016/j.ajt.2026.08.006. Crossref has no volume or pages yet; check before submission.
  - Truong et al. (2024). *Cell Genomics* 4:100523. https://doi.org/10.1016/j.xgen.2024.100523
  - Article numbers for the *Nat Commun* and *Commun Biol* papers are not shown in Crossref; take them from the journal pages.
- **Possibly missing citations:** the Bristol dataset (Haworth, 2020) and the SCALLOP Zenodo record (Folkersen, 2020) are cited in 5.9. Cite them here too if 5.2 names the repositories.
- **Facts still to verify:**
  - The deCODE figures of 4,907 aptamers and 35,559 Icelanders are not yet checked against Ferkingstad et al. (2021); Crossref has no abstract.
  - Most sample sizes in Table 5.2 come from the data READMEs, the settings files and the local GWAS Catalog. The IL-6/LOX-1, AST (342,990 + 150,068 = 493,058) and perceived-age (423,992) figures were checked during the revision. Spot-check the others against the papers.
  - Release versions and download dates in Table 5.1 are "Not recorded":

    - the GWAS Catalog, HPA, Reactome and 1000 Genomes files all carry the file date 17 Sep 2026;
    - the PubMed cache dates from about 29 Nov 2026;
    - the most recent "date added" in the GWAS Catalog is 29 May 2026.

    Add dates from any download notes, or state the file dates as the best available evidence.
- **Open decision:** how the 33 deCODE proteins, the discovery GWAS and the published scores were chosen. No rule is documented, so the draft states none, but an examiner may ask. For reference, the PAPOLG file was tested against 244 of the 267 candidates and none reached p < 5e-8.
- **Local file:** `published_PGS/inflammation/PGS000017_hmPOS_GRCh38.txt.gz`, the IBD score, is still on disk. It is gitignored and not read by anything.
- **Resolved:**
  - sample-size placeholders, filled as described above;
  - the Jung et al. method;
  - the ancestry differences, now stated in 5.2 and 5.5.

## 5.3. Data Quality Control and Preprocessing

Quality control was applied at each stage, because each stage uses a different resource. Every stage that excludes candidates, variants or samples writes an audit table with the reason for each exclusion: Step 1 (association ledger, multi-SNP records), Step 8 (reference matching and LD status), Step 10 (effect audit), Step 11 (variant and sample eligibility) and the variant audits of the published scores and the perceived-age comparison. Corrections to Steps 1–9 made during development are listed in Appendix X (Section 5.9).

**Candidate extraction.** An association was retained only if a domain gene appeared in its reported or mapped gene field and a domain keyword appeared in its trait description. Both were matched as whole words, ignoring case. For keywords, spaces and hyphens were interchangeable and regular plurals were accepted, but matches inside longer words were not counted ("redox" does not match "thioredoxin"). Requiring both conditions prevents pleiotropic genes from drawing in unrelated traits. Associations without an rsID were excluded. Haplotype and SNP–SNP interaction records were also excluded, because their p-value and risk allele describe the combination rather than a single variant; their SNPs were kept only if they also had a qualifying single-SNP association. For a SNP with several associations, the one with the lowest p-value was kept. The p-value was retained as an annotation and not combined with the biological evidence (Section 5.4).

**Annotation matching.** Gene fields listing several genes were split, and each gene was annotated separately. eQTLs were matched to GTEx by GRCh38 position, with indels shifted by one base to the GTEx anchor. Where the Catalog reports a risk allele, it had to be a GTEx allele on either strand. pQTLs were matched by rsID.

**Domain-level LD clumping.** Candidates were matched to the reference panel by rsID. Candidates whose rsID was absent or ambiguous, or whose LD could not be evaluated because they were monomorphic in the 525 founders, were reported separately rather than assumed independent. For the others, PLINK 2 computed r² from unphased dosages (Chang et al., 2015), and the selection was made in Python within each domain. SNPs were processed by within-domain rank, with ties broken by GWAS p-value and rsID. Each retained SNP removed all lower-ranked SNPs of its domain within 500 kb with r² ≥ 0.20. Domains were not clumped against each other, so each domain panel is complete. A missing r² for a pair within the window stopped the run.

**Trait-specific effects and harmonisation.** For each trait, the effect allele, other allele and signed effect of every ranked candidate present in the discovery GWAS were extracted. GRCh37 sources were reconciled with the UCSC chains (Hinrichs et al., 2006). For skin colour and tanning, the source positions were mapped to GRCh38; for IL-6 and LOX-1, the candidate positions were mapped to GRCh37 to find the source records. All scored variants were aligned to the GRCh38 panel. A variant was eligible only if:

- its effect was finite and non-zero;
- it was an autosomal biallelic single-nucleotide variant;
- its rsID identified one panel record at the expected position, with matching alleles, directly or on the opposite strand;
- it was not palindromic (A/T, C/G), unless documented evidence resolved its strand;
- it was polymorphic and had a call rate of at least 0.98.

Samples needed a call rate of at least 0.95. Missing genotypes were replaced by twice the frequency of the counted allele. The eligible variants were clumped again within each trait and domain, with the same window and threshold. Here, r² was computed in Python from dosages exported by PLINK 2, and a variant whose r² with a retained variant could not be calculated was excluded as a precaution. Residual LD between domains of the same trait was recorded but not removed.

**Standardisation.** Each score was standardised by its mean and standard deviation (without degrees-of-freedom correction) in the 525 founders, which are also the scoring sample. Every score therefore has mean 0 and standard deviation 1, so scores on different scales can be compared.

**Published scores.** The header of each scoring file had to match the expected PGS identifier, GRCh38 positions, weight type and number of variants. Only additive weights were accepted. Variants were excluded if they lacked a harmonised position, were not autosomal, had invalid or identical alleles or no inferable other allele, were palindromic single-nucleotide variants, or had a non-finite weight. Six scores were matched by rsID and harmonised position, with indels requiring an exact match of position and alleles, and three (actinic keratosis, AST, grip strength) by position and allele pair; both allowed for the opposite strand. Variants matching several panel records, sharing a record with another variant, or without any observed genotype were excluded.

Before comparison, each domain score was oriented to its published score. The domain score was reversed for skin colour and tanning, whose published scores point the other way. For grip strength, both scores were reversed so that higher values mean weaker grip. Reversing one score changes only the sign of the correlation.

**Perceived facial age.** Variants with p < 5 × 10⁻⁸ from Roberts et al. (2020) were selected. Variants with invalid identifiers, alleles, p-values or frequencies, zero or non-finite effects, INFO < 0.8 or palindromic alleles were excluded. The rest were mapped to GRCh38 (unique autosomal mappings only), harmonised to the panel (call rate ≥ 0.98, polymorphic) and clumped at r² ≥ 0.20 within 500 kb by p-value, giving one lead per locus. Each comparison was repeated after removing leads that were domain SNPs, lay within 500 kb of a domain SNP with r² ≥ 0.20, or had unevaluable LD with one. This removes agreement from shared loci but does not make the comparison independent, because both scores derive from the same GWAS (Section 5.7.1).

**Thresholds.** None of the thresholds was optimised for this study:

- *r² ≥ 0.20 within 500 kb* reduces redundancy between correlated variants. It was a project-specific choice, not varied in a sensitivity analysis, and LD estimated in Europeans does not establish redundancy in other ancestries.
- *Call rates ≥ 0.95 (samples) and ≥ 0.98 (variants)* limit missing genotypes and lie within common quality-control ranges (Anderson et al., 2010; Marees et al., 2018).
- *INFO ≥ 0.8* retains well-imputed variants (project-specific).
- *p < 5 × 10⁻⁸* is the conventional genome-wide significance threshold (Pe'er et al., 2008).

### Notes for 5.3 (delete before submission)

- **References to check:**
  - Chang et al. (2015). *GigaScience* 4. https://doi.org/10.1186/s13742-015-0047-8
  - Anderson et al. (2010). *Nat Protoc* 5:1564–1573. https://doi.org/10.1038/nprot.2010.116
  - Marees et al. (2018). *Int J Methods Psychiatr Res* 27. https://doi.org/10.1002/mpr.1608
  - Pe'er et al. (2008). *Genet Epidemiol* 32:381–385. https://doi.org/10.1002/gepi.20303
  - Hinrichs et al. (2006) and Roberts et al. (2020), as in 5.2.
- **Claims to check in the cited papers:**
  - That a sample call rate of 0.95 and a variant call rate of 0.98 "lie within the range used" in Anderson et al. (2010) and Marees et al. (2018).
  - The founder sentence: "Founder status excludes the parent–offspring relationships recorded in the pedigree." This is how the 1000 Genomes pedigree file defines founders; confirm that it matches your understanding.
- **Draft text to fix:**
  - The opening paragraph says each stage "writes an audit table listing every excluded item with its reason". 5.9 now describes the audits more cautiously.
  - The list also omits the Step 9 candidate-panel audit (`results/09_final_candidate_panel_audit.tsv`). Align the two sections.
- **For the Results chapter:**
  - Step 8: of 267 candidates, 237 were matched to the reference panel; 18 were missing, 12 ambiguous and 7 unevaluable. 141 SNPs were retained and 89 clumped.
  - 15 candidates and 11 panel SNPs have p > 5e-8.
  - Perceived age: of 9,851,866 source rows, 5,395 reached p < 5e-8. Of these:

    - 35 failed INFO ≥ 0.8;
    - 817 were palindromic;
    - 134 failed the matching or identity checks;
    - 2 were monomorphic;
    - 4,230 were clumped;
    - 177 leads remained.

    Source: `results/scores/perceived_age/benchmark_variant_audit.tsv`.
  - All 4,409 variants evaluated in the perceived-age audit had a call rate of 1.0, so the 0.98 threshold removed none.
  - The Step 11 exclusion reasons per trait are in `results/scores/<trait>/11_eligibility/eligibility_audit.tsv`.
- **Resolved:**
  - the Appendix X sentence was added (the appendix itself is still open);
  - the tie-break order of the Step 8 clumping;
  - the "finite and non-zero effect" rule;
  - the PubMed terms and evidence tiers, moved to 5.4;
  - the matching method for AK, AST and grip;
  - the direction of the score reversal;
  - the inferred other allele and the exclusion of variants with no observed genotype.

## 5.4. Biological Analysis Methods

Biological prioritisation scored the functional support for each candidate SNP. It ranked candidates but removed none. Five evidence layers, each scored 0–3, were combined into a weighted priority score, and candidates were ranked within their domain. The ranking set the order of LD clumping (Section 5.3), and three of its layers supplied the biological weights of the trait-specific scores.

**Biological domains.** Each of the eight domains was defined by 10–44 genes and 9–14 trait keywords, plus seven general skin-ageing terms such as "photoageing" shared by all domains. The lists are project-specific selections; they were not derived from a systematic review, and their sources were not documented. They are given in full in Appendix Y, with the PubMed terms and Reactome pathway identifiers. TP53 belongs to genomic stability and cellular senescence, and IL6 and CXCL8 to cellular senescence and inflammation.

**Evidence layers.** The eQTL and pQTL layers describe the variant; pathway, skin expression and literature describe the genes the GWAS Catalog maps to it (Table 5.4).

*Table 5.4. Evidence layers and their scores.*

| Layer           | Level                 | Source                  | 0                                                              | 1                                                                | 2                             | 3                            |
| --------------- | --------------------- | ----------------------- | -------------------------------------------------------------- | ---------------------------------------------------------------- | ----------------------------- | ---------------------------- |
| Pathway         | Gene, domain-specific | Reactome                | No human Reactome annotation, or no reviewed UniProt accession | Human annotation, but no direct or related pathway of the domain | Related pathway of the domain | Direct pathway of the domain |
| eQTL            | Variant               | GTEx v10, three tissues | No significant pair, or p ≥ 0.05                              | 10⁻⁵ ≤ p < 0.05                                               | 10⁻⁸ ≤ p < 10⁻⁵          | p < 10⁻⁸                   |
| pQTL            | Variant               | deCODE, 33 proteins     | No match, or p ≥ 5 × 10⁻⁸                                  | –                                                               | 10⁻⁸ ≤ p < 5 × 10⁻⁸     | p < 10⁻⁸                   |
| Skin expression | Gene                  | Human Protein Atlas     | nTPM < 1, or no skin record                                    | 1 ≤ nTPM < 10                                                   | 10 ≤ nTPM < 100              | nTPM ≥ 100                  |
| Literature      | Gene                  | PubMed                  | 0 publications                                                 | 1–10                                                            | 11–100                       | ≥ 101                       |

*p is the smallest p-value among the matched records. eQTL: one point is added for a significant pair in at least two of the three tissues, capped at 3.*

- *Pathway:* scored against the SNP's own domain only. Genes were mapped to reviewed human UniProt accessions (UniProt Consortium, 2025) and matched to the Reactome all-levels export (Milacic et al., 2024), so a subpathway annotation also counts for its parent pathways. For each domain, a few pathways were chosen as *direct* (core process; for example DNA Repair for genomic stability) and others as *related* (adjacent process; for example Cell Cycle Checkpoints). This selection is project-specific (Appendix Y).
- *eQTL:* the variant is associated with gene expression in skin or fibroblasts (GTEx Consortium, 2020). The extra point for several tissues rewards replicated regulatory support, although the tissues share donors. The target gene need not be the gene mapped to the SNP.
- *pQTL:* the variant is associated with a plasma protein level (Ferkingstad et al., 2021). Unlike GTEx, the deCODE files contain every tested variant, so a nominal p < 0.05 in one of 33 proteins is expected by chance. Support was therefore counted only at p < 5 × 10⁻⁸ (Pe'er et al., 2008), and a supported pQTL scores 2 or 3.
- *Skin expression* and *literature:* binned by order of magnitude, because both are highly skewed. The PubMed query combined the gene symbol with 36 terms, four general and four per domain (Appendix Y), so that no domain dominates through a larger vocabulary.

For SNPs mapped to several genes, each gene-level layer took the best gene's score. Missing evidence scored 0, but the evidence tables distinguish unavailable data, including failed queries, from absent support. A score of 0 means that no support was found under these rules, not that the gene lacks function.

**Priority score.** For candidate $i$,

$$
S_i = 2P_i + 1.5E_i + 1.5Q_i + X_i + 0.5L_i ,
$$

where $P_i$, $E_i$, $Q_i$, $X_i$ and $L_i$ are the pathway, eQTL, pQTL, skin-expression and literature scores (Table 5.4). $S_i$ ranges from 0 to 19.5. The weights are exploratory choices, set before the analysis and not fitted to any outcome. Pathway membership was weighted highest because it links the gene to the domain mechanism. The QTL layers followed as molecular associations of the variant itself, although they do not show that the variant acts through that gene or shares a causal variant with the GWAS signal (Giambartolomei et al., 2014). Skin expression describes only the gene. Literature received the lowest weight because publication counts also reflect research attention (Stoeger et al., 2018). Alternative weights were not evaluated. The GWAS p-value was excluded, because p-values from studies of very different sizes do not measure biological relevance; it only breaks ties in LD clumping.

**Priority classes.** For description only, the top 40 % of all candidates by score were labelled high, the next 35 % medium and the rest low. Tied candidates at a boundary can receive different labels. The classes affect no later step.

**Within-domain ranking.** Candidates were ranked within their domain by priority score using competition ranking (ties share a rank). The percentile

$$
\text{Percentile}_i = 1 - \frac{r_i - 1}{n - 1}
$$

with rank $r_i$ and $n$ candidates in the domain gives the best candidates percentile 1 regardless of domain size; a single candidate also receives 1. Ranking within domains prevents well-annotated domains from filling the top of a single list. The rank reflects relative support, not biological validity or genetic independence.

**Biological weighting of the trait-specific scores.** Each trait-specific score is a weighted sum of effect-allele dosages over the retained SNPs of one trait and domain. Three weightings were applied to the same SNPs:

- GWAS-weighted: $w_i = \beta_i$
- Equal-weighted: $w_i = \operatorname{sign}(\beta_i)$
- Biologically weighted: $w_i = \beta_i(1 + \alpha k_i)$

$\beta_i$ is the discovery effect, $\alpha = 0.10$ the default increment and $k_i$ (0–3) the number of supported layers among eQTL, pQTL and skin expression (score > 0). The weighting keeps each effect's direction but raises its magnitude by 10 % per supported layer, up to 30 %. Pathway and literature evidence were not included in the multiplier. Increments of 0, 0.10, 0.25, 0.50 and 1.0 were tested in a sensitivity analysis (Section 5.8); 0 reproduces the GWAS-weighted score. The priority-score weights were not varied.

**Assumptions.** These are revisited in the Discussion:

- Catalog-mapped genes were treated as candidates, although mapping does not establish the causal gene (Mountjoy et al., 2021).
- Plasma pQTLs give only indirect evidence for skin and cover 33 proteins.
- The five layers may overlap, so their sum is not five independent confirmations.
- A higher score indicates stronger support under the predefined rules, not causality, predictive performance or clinical relevance.

### Notes for 5.4 (delete before submission)

- **References to check:**
  - Giambartolomei et al. (2014). *PLoS Genet* 10:e1004383. https://doi.org/10.1371/journal.pgen.1004383
  - Stoeger et al. (2018). *PLoS Biol* 16:e2006643. https://doi.org/10.1371/journal.pbio.2006643
  - Mountjoy et al. (2021). *Nat Genet* 53:1527–1533. https://doi.org/10.1038/s41588-021-00945-5
  - Ferkingstad et al. (2021), GTEx Consortium (2020), Milacic et al. (2024), UniProt Consortium (2025) and Pe'er et al. (2008), as in 5.2 and 5.3.
- **Open decisions:**
  - **Why pathway and literature are left out of k.** The draft says only that they "contribute to the prioritisation but were not included in the multiplier". The code documents no reason. One reason you could give: both layers are close to saturation (218 and 197 of 267 candidates score 3), so they would raise almost every SNP by the same amount.
  - **Rationale for the weight order (2 / 1.5 / 1.5 / 1 / 0.5) and the multi-tissue bonus.** The wording follows your answer ("exploratory choices") and [docs/biological_prioritization.md](../docs/biological_prioritization.md). Check that it says what you mean.
  - **Step 6 weights were not varied.** The draft states this as a limitation. The simplest check would be equal layer weights compared by Spearman correlation with the current ranks. Not run; it would be a new analysis.
- **Still to build:** Appendix Y, with the full gene lists, keywords, PubMed terms and Reactome IDs.
- **For the Results chapter:**
  - 218 candidates score 3 for pathway and 197 for literature.
  - 40 candidates have pQTL support, all at score 3: 26 oxidative stress, 12 inflammation, 1 ECM and 1 pigmentation. The supporting proteins are mostly GSTM1 and GSTM4 (17 SNPs each), then STAT3, NFKB1 and CRP.
  - eQTL scores: 153 at 0, 22 at 1, 10 at 2 and 82 at 3.
  - Skin expression: 104 at 0, 94 at 1, 59 at 2 and 10 at 3.
  - Priority score: median 8.5, range 0–18.5.
  - In the reported run, no association matched two domains.
- **Resolved:**
  - the "gene absent from HPA" wording;
  - 5.5 now refers back to the weighting definitions;
  - the UniProt citation now uses the 2025 paper.

## 5.5. Experimental Design and Validation Strategy

**Validation strategy.** The study evaluated agreement between genetic scores, not prediction. No skin-ageing or trait measurements were available for the 525 reference individuals. Each domain score was therefore compared with an established polygenic score for the same or a related trait, computed in the same individuals, using Spearman's rank correlation (Section 5.8). Such agreement is exploratory evidence of convergent validity (Campbell & Fiske, 1959), not of predictive accuracy, clinical validity or causal mechanism. No model was fitted, so no training–test split was needed; validation in an independent phenotyped cohort was outside the scope of this thesis. *Computational verification* (below) confirms that each analysis reproduces the results it builds on; *validation* of biological meaning is addressed only indirectly.

**Use of the reference sample.** The 525 individuals provided LD, allele frequencies and standardisation, and were the sample in which all scores were compared. Their phenotypes were never used and no effects were fitted to them. Standardisation is a positive linear rescaling and does not change rank correlations. Whether any of them took part in the discovery cohorts could not be verified.

**Units of comparison.** A comparison pairs one domain score with one published score. The *primary* set has eight comparisons on seven traits: skin colour and tanning (pigmentation), gamma-glutamyltransferase (oxidative stress), C-reactive protein (inflammation), actinic keratosis (genomic stability and ECM, two comparisons), and aspartate aminotransferase and hand grip strength (mitochondrial function). LOX-1 and IL-6 are *sensitivity* comparisons, because their discovery effects and published scores come from the same SCALLOP meta-analysis, which may inflate agreement. The perceived-age comparison is separate (Section 5.7.1).

**Internal comparators.** Each comparison was repeated with variants of the domain or published score:

- *GWAS-weighted* score: the conventional baseline.
- *Equal-weighted* score: the contribution of effect magnitudes beyond SNP choice and direction.
- *Biologically weighted* score and its *increment sensitivity analysis*: the effect of up-weighting SNPs with functional evidence (Section 5.4).
- *Lead-SNP and top-k scores:* the retained SNPs ordered by discovery p-value, scored with GWAS weights for k = 1, 2, 3, 5, 10, 20, 30 (where available) and the full set.
- *Regional decomposition:* the published score split into variants within ±500 kb of any retained domain SNP and the remainder, each correlated with the GWAS-weighted domain score; repeated with ±1 Mb.

The three weightings use the same SNPs and individuals, so their differences reflect only the weights. The top-k scores and the regional components deliberately change the variants. The decomposition is descriptive: agreement outside the windows can arise from long-range LD, population structure or correlated polygenic signal, and the decomposition cannot separate shared biology from shared data.

**Sources of dependence and bias.** The reference individuals were shared across LD, standardisation and comparison. The discovery GWAS and the development cohorts of a published score may share participants (Table 5.5), so their errors may be correlated. LOX-1 and IL-6 share their discovery data entirely. No independent phenotyped cohort was available to assess inflated agreement. None of these sources can be fully excluded.

*Table 5.5. Possible participant overlap between discovery GWAS and published score.*

| Trait                      | Discovery GWAS               | Published score development                                                          | Overlap                                   |
| -------------------------- | ---------------------------- | ------------------------------------------------------------------------------------ | ----------------------------------------- |
| Skin colour, tanning       | GCAT (Iberian)               | UK Biobank                                                                           | None expected from the documented cohorts |
| Gamma-glutamyltransferase  | UK Biobank                   | UK Biobank                                                                           | Possible                                  |
| C-reactive protein         | UK Biobank and CHARGE        | UK Biobank                                                                           | Possible                                  |
| Actinic keratosis          | FinnGen R12                  | GWAS sources include FinnGen, UK Biobank, All of Us and MVP                          | Possible                                  |
| Aspartate aminotransferase | UK Biobank and Biobank Japan | Trained in All of Us; combines existing scores with undocumented development cohorts | Unknown                                   |
| Hand grip strength         | UK Biobank                   | UK Biobank                                                                           | Possible                                  |
| LOX-1, IL-6 (sensitivity)  | SCALLOP CVD-I                | Same SCALLOP meta-analysis                                                           | Shared discovery data                     |

*Development cohorts as listed in the PGS Catalog records (Table 5.3). The AST score combines existing scores with PRSmixPlus (Truong et al., 2024), whose input cohorts were not documented.*

Ancestry also differs in part between the discovery studies and the European reference: the skin colour and tanning effects come from an Iberian cohort, and the AST GWAS includes East Asian participants (Section 5.2).

**Verification checks.** Each follow-up analysis first reproduces the results it builds on:

- the scoring comparison reconstructs the GWAS-weighted score from per-SNP contributions, within a relative tolerance of 5 × 10⁻⁶, and its agreement within 10⁻⁴;
- the biological sensitivity analysis reproduces the reported agreement at increments 0.10 and 0, where 0 must equal the GWAS-weighted score exactly;
- the regional decomposition must use exactly the in-window variants of the original benchmark audit and reproduce its domain scores.

The outside-window component is the full score minus the regional component, so their sum is not an independent check. Bootstrap settings are given in Section 5.8, and the recording of inputs and software in Section 5.9.

### Notes for 5.5 (delete before submission)

- **References to check:**
  - Campbell & Fiske (1959). *Psychol Bull* 56:81–105. https://doi.org/10.1037/h0046016
  - Truong et al. (2024) and Roberts et al. (2020), as in 5.2.
- **Facts still to verify (Table 5.5):** the sources are the READMEs in each benchmark data folder.
  - **Skin colour and tanning, "None expected":** this assumes that GCAT is independent of UK Biobank and that the Privé et al. (2022) scores were trained in UK Biobank. Confirm against Privé et al.
  - **Actinic keratosis, "Possible":** the PGS Catalog lists FinnGen for PGS020001 with n = 498,569. That equals the FinnGen R12 discovery count (15,597 + 482,972), so overlap is probably more than possible. Consider "Likely".
  - **Hand grip strength, "Possible":** both the discovery GWAS and the published score use UK Biobank. Consider "Likely".
  - **AST:** the PGS Catalog lists All of Us for training and evaluation of PGS004721. The cohorts behind the input scores of PRSmixPlus are not documented.
  - **1000 Genomes samples in the discovery cohorts:** cannot be verified. The draft states this.
- **Draft text to fix:** the top-k bullet reads "where fewer than k SNPs were not retained", which is garbled. It means that values of k larger than the number of retained SNPs were omitted.
- **Open decision:** the primary and sensitivity split also has to reach the README, the CI table, the forest plot and the Results chapter. See the chapter-level list.
- **Resolved:**
  - the Jung et al. method;
  - the 5.7.1 and 5.9 cross-references now exist;
  - the ordering of the top-k SNPs by discovery p-value is stated.

## 5.6. Comparison Framework

Table 5.6 summarises the comparisons and the research questions they address. All were computed in the same 525 individuals and measured with Spearman's ρ (Section 5.8). The three comparison types should not be confused with the three weighting methods, which are compared within type 1. The first part of the research question, which domains and traits have sufficient evidence, is answered by descriptive analyses of the candidates and the panel, not by these comparisons.

*Table 5.6. Comparison framework.*

| Comparison type                    | Research question addressed                                                                    | Scores or analyses compared                                                                                                                                 | Evaluation measure                                                                       | Section    |
| ---------------------------------- | ---------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------- | ---------- |
| 1. Weighting methods               | Do alternative weighting methods change agreement with the published score?                    | GWAS-weighted, equal-weighted and biologically weighted domain scores, each against the same published score                                                | Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI                  | 5.4, 5.8   |
| 2. Agreement with published scores | How closely do the domain scores agree with established polygenic scores?                      | Domain score against a PGS Catalog score for the same or a related trait; 8 primary comparisons on 7 traits                                                 | ρ with 95 % CI                                                                          | 5.7, 5.8   |
| 3. Contributors and sensitivity    | Which SNPs and regions contribute to agreement, and how sensitive is it to the choices tested? | Lead-SNP and top-k scores                                                                                                                                   | ρ with 95 % CI; full minus lead-SNP Δρ with paired bootstrap 95 % CI                  | 5.5, 5.8   |
|                                    |                                                                                                | Regional decomposition of the published score, ±500 kb and ±1 Mb windows                                                                                  | ρ with each component, with 95 % CI                                                     | 5.5, 5.8   |
|                                    |                                                                                                | Biological increments 0, 0.10, 0.25, 0.50 and 1.0                                                                                                           | ρ with 95 % CI; Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI | 5.4, 5.8   |
|                                    |                                                                                                | IL-6 and LOX-1, 2 sensitivity comparisons with shared discovery data                                                                                        | As for types 1 and 2                                                                     | 5.5        |
| Separate: perceived facial age     | Do the domain SNPs carry signal for a phenotype related to visible ageing?                     | Domain scores (Step 7 ranking and Step 9 panel) against a score from the genome-wide significant leads, with all leads and after removing overlapping leads | ρ with 95 % CI; Δρ between weighting methods, with paired bootstrap 95 % CI           | 5.3, 5.7.1 |

*ρ, Spearman's rank correlation; Δρ, difference in ρ; CI, confidence interval. Types 1 and 2 cover 10 comparisons on 9 traits.*

The sensitivity analyses show how results change under the alternatives tested, not robustness to other choices.

### Notes for 5.6 (delete before submission)

- **References:** Roberts et al. (2020), as in 5.2.
- **To check:**
  - The mapping of the comparison types to the three parts of the research question follows paragraph 2 of "Research Questions and Hypotheses" in Master_Thesis_V3.docx. The draft notes that the first part is answered descriptively. Check that this matches how you will answer the questions in the Discussion.
  - The outline numbering in the .docx lacks 5.6.
- **Open decision:** the comparison order. Type 1 (weighting methods) compares the correlations that type 2 produces, so type 2 could come first. Swapping only needs renumbering.
- **Resolved:**
  - the heading was renamed "Comparison Framework" (the guidance line under it can go before submission);
  - the perceived-age descriptions in 5.1, 5.3 and 5.5 were corrected;
  - Step 7 is the primary perceived-age candidate set;
  - the youthfulness coding is stated in 5.7.1.

## 5.7. Baseline Methods and Benchmarking

**Reference approaches.** The external benchmarks are published PGS Catalog scores for traits related to the domains (Table 5.3). They were developed with genome-wide methods from far more variants than the domain scores contain. The internal references are the GWAS-weighted domain scores and their lead-SNP and top-k versions (Section 5.5). Neither is a gold standard for biological validity or for skin ageing.

**Choice of benchmark traits.** No published score measures a domain directly, so each domain was benchmarked against a trait that reflects part of its biology (Table 5.7). Only domains with eligible candidates could be evaluated.

*Table 5.7. Benchmark traits and their relevance to the domains.*

| Biological domain      | Benchmark trait            | PGS ID    | Biological relevance                                                                                                  | Category    |
| ---------------------- | -------------------------- | --------- | --------------------------------------------------------------------------------------------------------------------- | ----------- |
| Pigmentation           | Skin colour                | PGS001897 | Direct pigmentation phenotype                                                                                         | Primary     |
| Pigmentation           | Ease of tanning            | PGS001937 | Direct pigmentation response to UV                                                                                    | Primary     |
| Oxidative stress       | Gamma-glutamyltransferase  | PGS004336 | Glutathione metabolism; proposed marker of oxidative stress (Whitfield, 2001; Lee et al., 2004)                       | Primary     |
| Inflammation           | C-reactive protein         | PGS004335 | Circulating marker of systemic inflammation (Pepys & Hirschfield, 2003)                                               | Primary     |
| Genomic stability      | Actinic keratosis          | PGS020001 | Lesion arising from accumulated UV-induced DNA damage (Ziegler et al., 1994; Siegel et al., 2017)                     | Primary     |
| Extracellular matrix   | Actinic keratosis          | PGS020001 | Indirect: chronic UV exposure also degrades the dermal matrix (Fisher et al., 1996, 2002)                             | Primary     |
| Mitochondrial function | Aspartate aminotransferase | PGS004721 | Indirect: one of two isoenzymes is mitochondrial (Panteghini, 1990)                                                   | Primary     |
| Mitochondrial function | Hand grip strength         | PGS002143 | Indirect: muscle strength is associated with mitochondrial capacity (Zane et al., 2017; Gonzalez-Freire et al., 2018) | Primary     |
| Oxidative stress       | LOX-1 protein level        | PGS000260 | Receptor for oxidised LDL (Sawamura et al., 1997)                                                                     | Sensitivity |
| Inflammation           | IL-6 protein level         | PGS000252 | Inflammatory cytokine signalling (Tanaka et al., 2014)                                                                | Sensitivity |

The cited literature supports each trait–domain link but does not validate the trait as a proxy. Three proxies are particularly weak. Actinic keratosis relates to the ECM domain only through chronic UV exposure, which also induces matrix-degrading enzymes (Fisher et al., 1996). Most circulating AST reflects tissue damage and the cytosolic isoenzyme (Panteghini, 1990). Grip strength declines with age (Dodds et al., 2014) and is associated with muscle mitochondrial capacity, but is not specific to it (Zane et al., 2017; Gonzalez-Freire et al., 2018). Agreement for these traits is interpreted with caution. Inflammatory bowel disease was excluded as a disease outcome, because systemic inflammation was already represented by C-reactive protein and IL-6.

**Conditions for comparison.** All comparisons used the same 525 individuals and GRCh38 panel, the same quality-control principles (with source-specific matching, Section 5.3), aligned effect directions, and the same agreement measure and intervals (Section 5.8). Published weights were applied unchanged to the matched variants. Unmatched published variants were excluded, so a reconstructed score may differ from the original; the numbers of matched variants are reported. Fewer excluded variants do not by themselves make a benchmark more informative, because the impact depends on the weights and locations of the variants lost. Each benchmark records the checksums of its scoring file and upstream manifests and stores the individual-level scores, so the correlations can be recomputed (Section 5.9).

### 5.7.1. Comparison with perceived facial age

Because the benchmarks describe related traits rather than skin ageing, a further comparison used perceived facial age (Roberts et al., 2020). UK Biobank participants reported whether they look younger than, older than or about their age, coded 1, 0 and 0.5. The phenotype is self-reported perceived youthfulness, not a measure of skin ageing. Effects are log odds ratios, so higher scores mean a younger appearance.

Two scores were built in the 525 individuals: a *genome-wide comparison score* from the genome-wide significant, clumped leads (Section 5.3), and *domain scores* that apply the perceived-age effects to each domain's SNPs, built like the trait-specific scores with all three weightings. The Step 7 ranked candidates formed the primary analysis and the Step 9 panel an additional one. Domains without eligible candidates could not be compared.

Both scores come from the same GWAS, so a domain SNP that is, or is correlated with, a lead contributes to both. Each comparison was therefore repeated after removing such leads (Section 5.3). This tests whether agreement persists beyond directly shared or correlated variants. It does not provide independent evidence, predictive validity or causality.

### Notes for 5.7 and 5.7.1 (delete before submission)

- **References to check.** The bibliographic details below are confirmed in Crossref. Still check that each paper supports the sentence it is cited for, especially Panteghini (1990), cited for most circulating AST being cytosolic, and Zane et al. (2017) and Gonzalez-Freire et al. (2018), cited for grip strength and mitochondrial capacity.
  - Whitfield (2001). *Crit Rev Clin Lab Sci* 38:263–355. https://doi.org/10.1080/20014091084227
  - Lee et al. (2004). *Free Radic Res* 38:535–539. https://doi.org/10.1080/10715760410001694026
  - Pepys & Hirschfield (2003). *J Clin Invest* 111:1805–1812. https://doi.org/10.1172/JCI200318921
  - Ziegler et al. (1994). *Nature* 372:773–776. https://doi.org/10.1038/372773a0
  - Siegel et al. (2017). *Br J Dermatol* 177:350–358. https://doi.org/10.1111/bjd.14852 (online 2016)
  - Fisher et al. (1996). *Nature* 379:335–339. https://doi.org/10.1038/379335a0
  - Fisher et al. (2002). *Arch Dermatol* 138(11). https://doi.org/10.1001/archderm.138.11.1462. Crossref gives no page range; take it from the article.
  - Panteghini (1990). *Clin Biochem* 23:311–319. https://doi.org/10.1016/0009-9120(90)80062-N
  - Dodds et al. (2014). *PLoS One* 9:e113637. https://doi.org/10.1371/journal.pone.0113637
  - Zane et al. (2017). *Aging Cell* 16:461–468. https://doi.org/10.1111/acel.12568
  - Gonzalez-Freire et al. (2018). *Aging Cell* 17. https://doi.org/10.1111/acel.12725
  - Sawamura et al. (1997). *Nature* 386:73–77. https://doi.org/10.1038/386073a0
  - Tanaka et al. (2014). *Cold Spring Harb Perspect Biol* 6:a016295. https://doi.org/10.1101/cshperspect.a016295
  - Roberts et al. (2020), as in 5.2.
- **Optional:** say whether the PGS Catalog was searched for an extracellular-matrix trait. The draft explains why the AK score is a weak ECM proxy, but not whether an alternative was looked for.
- **For the Results or Discussion chapters:**
  - **IL-6 and the MHC:** about half (49.7 %) of the IL-6 score's total absolute weight lies in the GRCh38 MHC (chr6:28.51–33.48 Mb). That region holds 3,307 of the 411,965 used variants, and the 10 largest weights are all there. Absolute weight ignores allele frequency, LD and genotype variation, so it does not show that agreement depends on the MHC.
  - **Unequal score sizes:** published scores of up to millions of variants are compared with domain scores of 2 to 40 SNPs. This is part of the design, but the Discussion should come back to it.
- **Resolved:**
  - the [ref] placeholders were filled;
  - the corrections to 5.3 (matching, direction, extra rules);
  - the perceived-age call-rate check (moved to the 5.3 notes);
  - the Jung et al. method placeholder.

## 5.8. Evaluation Metrics and Statistical Analyses

**Agreement measure.** Agreement was measured by Spearman's rank correlation ρ across the 525 individuals, with tied values given average ranks. A rank-based measure suits the question of whether two scores rank individuals similarly: the scores are on different scales and need not be linearly related, and scores from few SNPs take few distinct values. Standardisation does not change ρ. Where a score was constant, ρ is undefined and was not reported.

**Confidence interval for ρ.** The primary 95 % interval used the Fisher z transformation with the Bonett–Wright (2000) variance for Spearman's ρ:

$$
z = \operatorname{atanh}(\hat{\rho}) , \qquad SE = \sqrt{\frac{1 + \hat{\rho}^2/2}{n - 3}} , \qquad CI_{95\%} = \tanh\left(z \pm 1.96 \times SE\right) ,
$$

with $n = 525$. The back-transformed interval stays within −1 and 1. Because the approximation may be less accurate for scores from one or a few SNPs, a percentile bootstrap interval was calculated as well (Efron & Tibshirani, 1993).

**Bootstrap procedure.** In each replicate, 525 individuals were drawn with replacement, their scores re-ranked and ρ recomputed; the 2.5th and 97.5th percentiles gave the interval (Table 5.8).

*Table 5.8. Bootstrap settings.*

| Parameter                 | Value                                                         |
| ------------------------- | ------------------------------------------------------------- |
| Replicates                | 10,000                                                        |
| Resampling unit           | Individual, with replacement                                  |
| Sample size per replicate | 525                                                           |
| Pairing                   | The same drawn individuals for all scores within a comparison |
| Interval                  | 2.5th and 97.5th percentiles                                  |
| Random seed               | 20261207, with a new generator for each comparison            |
| Undefined replicates      | Excluded (all resampled values of a score equal)              |

Pairing makes the replicates comparable across weighting methods, lead-SNP and full scores, and biological increments. A new generator per comparison makes each interval independent of which other comparisons were run, but all comparisons share the same sequence of resamples, so their intervals are not independent. The bootstrap does not assume normality but does assume independent individuals.

**Differences between scores.** Weighting methods were compared with the GWAS-weighted baseline by

$$
\Delta\rho = \rho_{\mathrm{method}} - \rho_{\mathrm{GWAS\text{-}weighted}} ,
$$

both correlations being with the same published score; a positive Δρ means higher agreement than the baseline. Because the two correlations are dependent, separate intervals do not give a valid interval for the difference, so Δρ was bootstrapped in pairs. The same applies to $\Delta\rho_{\mathrm{full-lead}} = \rho_{\mathrm{full}} - \rho_{\mathrm{lead}}$, the change in agreement when the remaining SNPs are added to the lead SNP. Neither difference is a proportion of explained variance. When all SNPs of a score share the same biological multiplier, the biologically weighted score is a positive multiple of the GWAS-weighted score, so Δρ = 0 by construction.

*Table 5.9. Statistical measures by analysis.*

| Analysis                      | Statistical measures                                                                                                                                          |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Main benchmark comparisons    | ρ of each weighting method with the published score, with Fisher-z and bootstrap 95 % CIs                                                                    |
| Weighting-method comparisons  | Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CIs                                                                                      |
| Lead-SNP comparison           | ρ of the lead-SNP and full scores, with Fisher-z and bootstrap 95 % CIs; $\Delta\rho_{\mathrm{full-lead}}$ with paired bootstrap 95 % CI                   |
| Top-k analysis                | ρ of each top-k score, with Fisher-z 95 % CI                                                                                                                 |
| Regional decomposition        | ρ with the full published score and its regional and outside components, with Fisher-z 95 % CIs                                                              |
| Biological-weight sensitivity | ρ at each increment, with Fisher-z 95 % CI; Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI                                          |
| Perceived-age comparison      | ρ by weighting method, domain and candidate set, before and after overlap removal, with Fisher-z and bootstrap 95 % CIs; Δρ with paired bootstrap 95 % CIs |

**Interpretation of uncertainty.** The analyses were exploratory. Estimates are reported with 95 % intervals without multiple-testing adjustment, and no hypothesis tests or p-values were computed for score agreement; the discovery p-values only selected and ordered variants. Findings were interpreted by effect size, uncertainty and the number of comparisons. At $\hat{\rho} = 0$ the Fisher-z interval extends about ±0.086, which describes precision, not a detection threshold. Whether an interval includes zero was judged from unrounded values, with extra decimals reported where needed, and limits very close to zero were described with caution.

**Assumptions and limitations.** Both interval methods assume independent individuals. Founders may still be related, and allele-frequency differences between the five European populations can create covariation between scores, so the intervals may not have nominal coverage; this was not assessed. Ties and discrete score distributions reduce the accuracy of both methods. The intervals reflect only the sampling of individuals, not uncertainty in the GWAS effects, the published weights or variant selection.

### Notes for 5.8 (delete before submission)

- **References to check:**
  - Bonett & Wright (2000). *Psychometrika* 65(1):23–28. https://doi.org/10.1007/BF02294183 (verified)
  - Efron & Tibshirani (1993). *An Introduction to the Bootstrap*. Chapman & Hall. https://doi.org/10.1201/9780429246593. The DOI is for the 1994 CRC reprint. Use the same year as in chapter 6.
- **Verified against the code:**
  - `fisher_ci`, `bootstrap_spearman` and `percentile_ci` in [scripts/thesis_figures.py](../scripts/thesis_figures.py). z is 1.959963984540054. Percentiles use `np.quantile` with linear interpolation.
  - A new generator with seed 20261207 is created for each comparison in all four scripts and in [pipeline/perceived_age_comparison.py](../pipeline/perceived_age_comparison.py). As a consequence, all comparisons share the same resampled individuals; the draft states this.
- **Still open:**
  - **Undefined bootstrap replicates:**

    - main benchmark: none (`undefined_bootstrap_replicates: {}` in [results/thesis_figures/manifest.json](../results/thesis_figures/manifest.json));
    - perceived age: 10,000 valid draws in every defined row;
    - [scripts/scoring_comparison.py](../scripts/scoring_comparison.py) and [scripts/biological_sensitivity.py](../scripts/biological_sensitivity.py) drop them without counting.

    The draft states the rule only.
  - **Table 5.9:** add the two descriptive measures without intervals if the Results chapter uses them. These are the rank correlation of the biologically weighted with the GWAS-weighted score (sensitivity analysis), and of the regional component with the full published score (regional decomposition).
- **For the Results or Discussion chapters:**
  - **Borderline intervals at increment 0.50:** for ease of tanning the lower limit is +0.000297142, which excludes zero. For skin colour the upper limit is +0.0000973669, which includes zero. Both round to 0.000. The perceived-age pigmentation interval (Step 7, biological minus GWAS-weighted) has a lower limit of −0.0002. Sources: [results/biological_sensitivity/sensitivity.tsv](../results/biological_sensitivity/sensitivity.tsv) and [results/scores/perceived_age/summary.md](../results/scores/perceived_age/summary.md).
  - **Lead-SNP and full ρ with opposite signs:** hand grip strength (lead +0.047, full −0.023) and IL-6 (lead −0.028, full +0.064). This is why no ratio is reported.
  - **Δρ = 0 by construction:** actinic keratosis in the ECM domain, where both SNPs have the same evidence count.
  - **Precision:** 1.96 × √(1/522) = 0.0858 at ρ = 0.
- **Repository:** [results/scoring_comparison/manifest.json](../results/scoring_comparison/manifest.json) records numpy 2.0.2 and pandas 2.2.3. The other manifests record numpy 2.5.5 and pandas 2.3.3, so the scoring comparison ran in a different environment. This is relevant to 5.9 and 6.8.
- **Resolved:** the following were removed on request: the "touching zero" rule, the Bonferroni sentence, and the fraction of ρ reached by the lead SNP.

## 5.9. Ethics, Data Access, and Reproducibility

**Ethics and privacy.** No participant data were collected and no individual phenotypes were used. Individual genetic scores were, however, calculated from the openly released 1000 Genomes genotypes of the 525 founders (The 1000 Genomes Project Consortium, 2015; Byrska-Bishop et al., 2022), identified only by their public sample identifiers. The participants consented to public release of their data, without identifiers or medical information, for research use (IGSR, 2015). All other inputs were summary-level data, published scores or annotation resources. The scores were calculated only to compare methods, were not interpreted for any individual, are not clinically validated and are treated as individual-level derived data. [Ethics: whether this use of the 1000 Genomes data required ethics approval or a formal exemption under the applicable institutional requirements is to be confirmed.]

**Data access and terms of use.** Access and reuse conditions differ between resources (Table 5.10). Most are open; FinnGen requires an online request and deCODE a download form. The conditions shown are those published at the time of writing; the terms in force at download were not recorded. Each resource is cited as its provider requests, and these terms are separate from the licence of the project code (Section 5.9.1).

*Table 5.10. Access and reuse conditions of the external resources, as published by the providers.*

| Resource                                                                 | Access                                                   | Terms stated by the provider                                                                                         |
| ------------------------------------------------------------------------ | -------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| GWAS Catalog, including discovery summary statistics obtained through it | Open download                                            | EMBL-EBI Terms of Use, with attribution; summary statistics CC0 unless otherwise stated (GWAS Catalog, 2026)         |
| Human Protein Atlas                                                      | Open download                                            | CC BY 4.0 (Human Protein Atlas, 2026)                                                                                |
| GTEx v10 QTL tables                                                      | Open-access tier of the GTEx Portal                      | [Portal terms not verified]                                                                                          |
| deCODE pQTL summary statistics                                           | Download form on the provider's website                  | [Terms not verified]                                                                                                 |
| PubMed (NCBI E-utilities)                                                | Public web service                                       | NCBI usage policies and rate limits; no NCBI restrictions on data use, but third-party rights may apply (NCBI, 2026) |
| UniProt REST API                                                         | Public web service                                       | CC BY 4.0 (UniProt Consortium, 2026)                                                                                 |
| Reactome                                                                 | Open download                                            | CC0 (Reactome, 2026)                                                                                                 |
| 1000 Genomes high-coverage collection                                    | Open access; PLINK 2 files from the PLINK resources page | EMBL-EBI Terms of Use; conditions vary by collection; citation required (IGSR, 2026)                                 |
| PGS Catalog scoring files                                                | Open download                                            | EMBL-EBI Terms of Use, plus any score-specific author terms (PGS Catalog, 2026)                                      |
| FinnGen R12 summary statistics                                           | Online request                                           | Free scientific use with acknowledgement; not for product development, marketing or health claims (FinnGen, 2026)    |
| SCALLOP CVD1 summary statistics                                          | Open download (Zenodo)                                   | CC BY 2.0 (Folkersen, 2020)                                                                                          |
| Perceived-age summary statistics (University of Bristol)                 | Open download                                            | CC BY 4.0 (Haworth, 2020)                                                                                            |
| UCSC liftOver chain files                                                | Open download                                            | [Terms not verified]                                                                                                 |

The raw input files are not in the repository, mainly because of their size, and redistribution conditions were not established for the resources obtained by request or form. The repository does contain small derived extracts, such as the curated effect sizes and the evidence tables of Steps 2–5. [Data redistribution: whether the provider terms permit these extracts to be shared, in particular for deCODE and FinnGen, is to be confirmed.] The perceived-age data are cited as the deposited dataset (Haworth, 2020) and the publication as Roberts et al. (2020).

**Traceability and reproducibility.** *Traceability* means that the inputs, settings and steps behind a result can be identified; *computational reproducibility*, that the results can be recreated from the same inputs and software; *scientific replication*, that the findings hold in independent data. The measures below support the first two, within the limits listed at the end; replication was out of scope.

Many files are identified by SHA-256 checksums, which change with any change to a file. They let a step reject an input that has changed since it was recorded. Because they were calculated locally, they cannot show that a file matches the provider's release; in particular, the original 1000 Genomes download could not be authenticated, and the prepared panel is identified by local checksums. The raw files of Steps 2–5 have no recorded checksums, and the PubMed and UniProt queries are documented only by the stored values. What is recorded differs by stage (Table 5.11; implementation in Sections 6.3 and 6.4).

*Table 5.11. Records kept for traceability, by pipeline stage.*

| Pipeline stage             | Records kept                                                                                                                             |
| -------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------- |
| Steps 1–7                 | Result tables only; Step 1 records the checksum of the GWAS Catalog file in its ledger. No manifests.                                    |
| Step 8                     | Manifest: checksum of the Step 7 table, LD settings, PLINK command and version, reference sample identifiers and genotype file checksums |
| Step 9                     | Report with the checksum of its Step 8 input and confirmation that the Step 8 manifest was verified                                      |
| Steps 10–13               | A manifest per stage with input and output checksums; each stage verifies the records it builds on                                       |
| Published-score benchmarks | Manifest with the scoring-file checksum, reference checks, exclusion counts and PLINK commands; per-variant matching audit               |
| Follow-up analyses         | Manifest with parameters, random seed, input and output checksums and, where recorded, library versions                                  |

**Parameters, software and testing.** Domain definitions, thresholds and priority weights are defined in `pipeline/config.py`, and each trait's settings in a JSON file. Other parameters are named constants or command-line arguments whose values are written to the manifests. All bootstrap analyses used the seed 20261207 (Section 5.8). The reported analyses used Python 3.13.7 and PLINK v2.0.0-a.7.10 (Chang et al., 2015) with pandas, NumPy, PyArrow, Matplotlib and Requests (Section 6.5). The PLINK version is recorded in every relevant manifest, but the Python dependencies are specified only as version ranges, without a lock file or container. The code is covered by 433 automated tests on small synthetic data, run on Python 3.10–3.12 without PLINK 2 (Section 6.7). Passing tests show that the code behaves as specified, not that the results are scientifically valid.

**Audit trails and corrections.** Exclusions are recorded with their reasons in the audit tables of the selection steps, the trait-specific scores and the benchmarks (Section 5.3); the large benchmark matching audits are kept locally only. A correction log records each methodological correction made during development, the affected steps and outputs, and the commit holding the earlier results (Appendix X).

**Limitations.** The analysis cannot be reproduced exactly, because:

- release versions and retrieval dates were not recorded for several resources (Table 5.1);
- the original 1000 Genomes download could not be authenticated;
- PubMed and UniProt change over time, so new queries can return different values;
- dependencies are specified as version ranges without a lock file;
- the full analysis requires several documented commands rather than one script (Section 6.8);
- the test environment differs from the one that produced the results.

The records therefore support traceability, but do not guarantee exact recreation of every result.

### 5.9.1. Data and code availability

The code, configuration and results are held in a Git repository at https://github.com/michelepfister/skin-ageing-polygenic-scores, which is private at the time of writing. [Repository access: to be decided before submission, either public release or access for the examiners.] The package metadata declares the MIT licence, but the repository has no licence file. [Licence file: to be decided.] No release tag, archive or DOI exists yet, and the package version 1.0.0 does not identify a commit. The version used for this thesis is [release tag or commit, and DOI if archived].

The repository includes the source code and tests with their synthetic data; the configuration and trait settings; the curated effect extracts; the result tables of Steps 1–9; the Step 10–13 checkpoints of each trait, including the individual scores of the 525 reference individuals under their public identifiers; the benchmark and follow-up tables with their manifests and audits, except the large matching audits; the summary figures; and the script, sample list, validation counts and checksums of the reference panel. The Step 8 LD working files, the benchmark matching audits and most per-trait Step 13 figures are excluded by the ignore rules and can be regenerated (Section 6.8).

To reproduce the analysis, the GWAS Catalog, Human Protein Atlas, GTEx, deCODE, Reactome, 1000 Genomes, PGS Catalog, perceived-age and UCSC chain files must be obtained from the sources in Table 5.1. The full discovery summary statistics are needed only to regenerate the effect extracts. Local copies can be compared with the recorded checksums where these exist (Table 5.11).

### Notes for 5.9 and 5.9.1 (delete before submission)

- **Outstanding decisions (bracketed in the draft):**

  1. **Ethics approval or exemption.** Confirm with your supervisor. The repository holds 36 `individual_scores.tsv` files under public 1000 Genomes sample IDs.
  2. **Repository access.** The repository is private; confirmed with `gh` on 16 Dec 2026. Make it public or give the examiners access.
  3. **Licence file.** MIT is declared only in [pyproject.toml](../pyproject.toml).
  4. **Thesis release.** There is no tag, release or DOI. Version 1.0.0 is not tied to a commit, and the current branch head contains draft notes.
  5. **Redistribution of derived extracts.** These include the deCODE-derived minimum p-values in [results/03_eqtl_pqtl_evidence.tsv](../results/03_eqtl_pqtl_evidence.tsv) and the FinnGen (actinic keratosis) and SCALLOP (IL-6, LOX-1) values in the `data/` effect extracts. SCALLOP is CC BY 2.0; FinnGen states no redistribution rule.
- **References to check:**

  - The 1000 Genomes Project Consortium (2015). *Nature* 526:68–74. https://doi.org/10.1038/nature15393
  - Byrska-Bishop et al. (2022), Roberts et al. (2020) and Chang et al. (2015), as in 5.2 and 5.3.
  - Haworth, S. (2020). *Summary results of GWAS for perceived age (02/2020)*. University of Bristol. https://doi.org/10.5523/bris.21crwsnj4xwjm2g4qi8chathha
  - Folkersen, L. (2020). *SCALLOP CVD1* [dataset]. Zenodo. https://doi.org/10.5281/zenodo.2615265
  - Provider pages, all accessed 16 Dec 2026:
    - IGSR (2015), https://www.internationalgenome.org/sample_collection_principles
    - IGSR (2026), https://www.internationalgenome.org/IGSR_disclaimer
    - GWAS Catalog (2026), https://www.ebi.ac.uk/gwas/docs/about
    - Human Protein Atlas (2026), https://www.proteinatlas.org/about/licence
    - NCBI (2026), https://www.ncbi.nlm.nih.gov/home/about/policies/
    - UniProt Consortium (2026), https://www.uniprot.org/help/license
    - Reactome (2026), https://reactome.org/license
    - PGS Catalog (2026), https://www.pgscatalog.org/about/
    - FinnGen (2026), https://www.finngen.fi/en/access_results
  - The EMBL-EBI terms that several of these refer to: https://www.ebi.ac.uk/about/terms-of-use
- **Draft text to fix:** the licence page is cited as "UniProt Consortium (2026)" and the paper as "UniProt Consortium (2025)". They are easy to confuse; consider "UniProt (2026)" for the page.
- **Facts still to verify (marked [ ] in Table 5.10):**

  - **GTEx:** the portal pages are rendered by JavaScript. The split between open access and dbGaP is confirmed, but not the licence name.
  - **deCODE:** neither the summary-data page nor the form page shows any terms.
  - **UCSC chain files:** not checked.
- **1000 Genomes consent:**

  - The sample collection principles page (approved 30 June 2015) gives the consent criteria of the project's ELSI group, including public release "but no individual identifiers or medical information".
  - It does not say directly that no phenotypes were collected.
  - No explicit IGSR statement prohibiting re-identification was found.
- **Repository contents (checked with `git ls-files`):**

  - Eight PDFs are tracked despite the `*.pdf` rule, because they were force-added: the four summary figures and four Step 13 figures for tanning and skin colour.
  - On disk there are 37 Step 13 figures; 4 are tracked.
  - Before making the repository public, also check:
    - `Thesis doc/Master_Thesis_V3.docx` and the chapter drafts;
    - the presentation;
    - the tracked Office lock file `presentations/skin_ageing_progress_meeting/~$skin_ageing_progress_meeting.pptx`. `.gitignore` only covers `~$*.docx`.
- **Provenance gaps:**

  - The raw inputs of Steps 2 to 5 (HPA, GTEx, deCODE, Reactome) have no checksum in any manifest.
  - Step 1 records the GWAS Catalog checksum in every row of `01_gwas_associations.tsv`, and Step 10 records it as `catalog_sha256`.
  - No manifest records the Python version; 3.13.7 comes from the documented environment (Section 6.5).
- **Other:**

  - CI installs `requirements-dev.txt`, which is `requirements.txt` plus pytest and ruff.
  - The FinnGen access page lists DF13 as the latest release; R12 was used.
  - Appendix X still needs to be written, from [docs/corrections.md](../docs/corrections.md).
- **Resolved:**

  - **PGS Catalog licences:** the "Terms and Licenses" field of all nine benchmark scores holds only the default statement: cite appropriately, and follow any licensing restrictions set by the authors. This was checked through the PGS Catalog API on 16 Dec 2026. No score has its own licence, so the Table 5.10 row stands.
  - The ethics sentence, the "no health information" claim and the generic terms sentence were replaced.
  - The note saying PDFs are gitignored was corrected.
  - "Small sampled and synthetic" test data, in the Automated testing paragraph of 5.9 and in the 5.9.1 list, now reads "synthetic". This is consistent with Section 6.7: the fixtures are written by hand with invented values and contain no samples of the real resources.

  I deleted the template description under every heading and all "Draft" labels in both chapters. I then condensed each section, without the review notes:

  |           | Before       | After       | Change |
  | --------- | ------------ | ----------- | ------ |
  | Chapter 5 | 14,460 words | 8,246 words | −43%  |
  | Chapter 6 | 14,358 words | 7,887 words | −45%  |
