# 5. Materials and Methods

Explain how the research is conducted and evaluated in enough detail to support reproduction.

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
> - Figure 5.1 is drawn and placed after the 5.1 draft. The SVG and PNG files and the caption are in `Thesis doc/figures/`; the PDF export is not tracked because of the `*.pdf` ignore rule.
> - Chapter 6 has been revised (16 December 2026). The three inaccuracies found during this review are corrected there: the scope of PLINK 2 (6.2), the variant matching in Step 11 (6.4) and the LD computation (6.5).

## 5.1. Overall Study Design

Describe the full research workflow, from input data to evaluation and biological interpretation. A workflow diagram is useful here.

### Draft

This study followed an exploratory, comparative design and was carried out entirely in silico, using publicly available GWAS summary statistics, functional annotation resources and a public genotype reference panel. No phenotyped target sample independent of the discovery data was available, so predictive performance was not estimated. The study instead examined how biologically prioritised variant sets translate into domain-specific polygenic scores, how these scores relate to established polygenic scores (PGS) for related traits, and how this relationship depends on the choice of variants and weights.

The analyses were organised around eight biological domains of skin ageing: genomic stability, mitochondrial function, cellular senescence, inflammation, oxidative stress, barrier and epidermal maintenance, extracellular matrix (ECM), and pigmentation. Each domain was defined by a curated gene list and a set of trait keywords (Section 5.4). All eight domains were carried through the workflow, and domains without candidate variants were retained and reported as empty.

The workflow had three stages (Figure 5.1).

**Stage 1: candidate selection and prioritisation.** Candidate single-nucleotide polymorphisms (SNPs) were selected from GWAS Catalog associations that involved a gene from a domain's gene list and a trait matching one of the domain's keywords. Each candidate was annotated with five layers of biological evidence: gene expression in skin, expression and protein quantitative trait loci (eQTL and pQTL), literature support and pathway membership (Sections 5.2 and 5.4). The layers were combined into a priority score, and the candidates were ranked within their domain, so that the ranking of one domain does not depend on the number or strength of candidates in the others.

**Stage 2: two branches from the domain ranking.** The full within-domain ranking produced in Step 7 was the common starting point of two separate branches.

- *Domain candidate panel.* The ranked candidates were clumped for linkage disequilibrium (LD) within each domain. Of two correlated candidates, the higher-ranked one was retained, rather than the one with the smaller GWAS p-value (Section 5.3). The panel summarises the best-supported loci of each domain, independently of any particular trait.
- *Trait-specific polygenic scores.* For each benchmark trait, signed effect sizes from a documented discovery GWAS were assigned to the ranked candidates for which they were available. These candidates were harmonised to the reference panel, checked for quality and clumped for LD again, separately within each trait and domain (Section 5.3). Scores were calculated with three weighting schemes: GWAS effect sizes, equal weights retaining only the direction of effect, and effect sizes up-weighted by functional evidence (Section 5.4). Each score was then standardised against its reference distribution.

Because the trait-specific scores start from the full ranking rather than from the panel, they can contain SNPs that are not in the candidate panel. A panel SNP may lack an effect estimate in the discovery GWAS or fail the trait-level eligibility checks. The independent trait-level clumping can then retain a correlated SNP that was removed from the panel. Deriving both branches from the same ranking keeps them comparable, while each branch applies LD clumping to its own set of SNPs.

LD was estimated, and all scores were calculated, in the 525 European-ancestry pedigree founders of the 1000 Genomes Project high-coverage GRCh38 collection (Section 5.2).

**Stage 3: evaluation.** The trait-specific scores were evaluated in three ways (Sections 5.5 to 5.7):

1. the three weighting schemes were compared on identical SNPs and samples;
2. each score was compared with a published PGS for the same or a related trait from the PGS Catalog;
3. the agreement was decomposed into the contributions of individual SNPs and genomic regions, and its sensitivity to analysis choices was assessed.

The primary benchmark set comprised eight comparisons covering seven traits. Two further comparisons, for the plasma proteins LOX-1 and IL-6, were treated as a sensitivity analysis, because their discovery GWAS and published scores derive from the same study (Section 5.5). Agreement with a published score indicates that a domain score captures part of the same genetic signal. It does not establish predictive performance or the biological validity of the domain assignment.

In a separate analysis, domain scores weighted by perceived-age effects were compared with a score built from the genome-wide significant loci for perceived facial age (Section 5.7.1). The biological interpretation drew on the domain composition of the panel, the evidence supporting the retained SNPs, and the loci and regions that drive agreement with the published scores.

The workflow was implemented as a step-wise Python pipeline (Chapter 6). From LD clumping onwards, the steps record the checksums of their key input files together with the parameters used, so that results can be traced to the data and settings that produced them (Section 5.9).

![Figure 5.1. Overall study workflow](figures/Figure_5_1_Study_workflow.png)

*Figure 5.1. Overall study workflow. Within each biological domain, the Step 7 ranking provides the starting point for two separate analyses. Each trait-specific score uses its own eligible variants and linkage disequilibrium (LD) clumping, so it can include variants outside the Step 9 candidate panel. Dashed arrows indicate the shared 1000 Genomes reference genotypes. Agreement with published polygenic scores (PGS) is assessed across weighting methods. The separate perceived-age analysis uses both candidate sets and repeats the comparison after removing overlapping lead variants.*

### Notes for 5.1 (delete before submission)

- **References:** none in the 5.1 draft. The resources are cited where they are described in 5.2.
- **Open:**
  - Check that the labels in Figure 5.1 match the final wording of the text. The figure shows the three stages but not the number of reference individuals (n = 525), which the earlier placeholder asked for; add it if wanted.
  - Check that the scope list in Master_Thesis_V3.docx names all eight domains.
  - Its outline still lacks 5.6 Comparison Framework.
- **Draft text, optional:**
  - "From LD clumping onwards, the steps record the checksums of their key input files" is correct.
  - Step 1 also records the checksum of the GWAS Catalog file (Table 5.11), and 5.9 says so. Mention it here only if you want 5.1 to be complete.
- **For the Results chapter:** the counts below stay out of Methods.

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
- **Resolved:** the resource citations are in 5.2. Figure 5.1 is drawn and placed after the draft, with the caption from `Thesis doc/figures/Figure_5_1_caption.txt`.

## 5.2. Datasets, Sources, and Selection Criteria

Identify the datasets, their provenance, sample sizes, relevant metadata, and inclusion or exclusion criteria.

### Draft

All data used in this study were publicly available summary-level data or open-access genotype data. Table 5.1 lists the resources, their versions and their purpose. The paragraphs below describe their provenance and characteristics. Filtering, harmonisation and quality control are described in Section 5.3, and the use of each resource as evidence in Section 5.4.

*Table 5.1. Data resources used in this study.*

| Data resource | Version or release | Genome build | Access or download date | Purpose in the study | Reference |
|---|---|---|---|---|---|
| NHGRI-EBI GWAS Catalog, full associations file (download format v1.0) | Not recorded | GRCh38 | Not recorded | Candidate SNP selection; study context for effect curation | Sollis et al. (2023) |
| Human Protein Atlas, RNA GTEx tissue gene data | Not recorded | – | Not recorded | Skin expression evidence | Uhlén et al. (2015) |
| GTEx eQTL significant variant–gene pairs and eGene tables, three tissues | v10 | GRCh38 | Not recorded | eQTL evidence | GTEx Consortium (2020) |
| deCODE plasma pQTL summary statistics, 33 proteins | Not recorded | GRCh38 | Not recorded | pQTL evidence | Ferkingstad et al. (2021) |
| PubMed, through NCBI E-utilities | Queried at run time; not recorded | – | Not recorded | Literature evidence | Sayers (2010) |
| UniProt REST API | Queried at run time; not recorded | – | Not recorded | Mapping of gene symbols to UniProt accessions for pathway evidence | UniProt Consortium (2025) |
| Reactome, UniProt2Reactome_All_Levels mapping file | Not recorded | – | Not recorded | Pathway evidence | Milacic et al. (2024) |
| 1000 Genomes Project high-coverage collection, PLINK 2 files from the PLINK resources page | Upstream release not authenticated | GRCh38 | Not recorded | LD reference, allele frequencies and scoring sample | Byrska-Bishop et al. (2022) |
| Discovery GWAS summary statistics, nine traits | See Table 5.2 | GRCh37 or GRCh38 | Not recorded | Effect sizes for the trait-specific scores | See Table 5.2 |
| PGS Catalog harmonised scoring files, nine scores | Scoring-file format 2.0 | GRCh38 (harmonised positions) | Not recorded | Benchmark scores | Lambert et al. (2021); see Table 5.3 |
| Perceived-age GWAS summary statistics, University of Bristol data repository | Not recorded | GRCh37 | Not recorded | Perceived-age comparison | Roberts et al. (2020) |
| UCSC liftOver chain files, hg19ToHg38 and hg38ToHg19 | Not recorded | GRCh37 and GRCh38 | Not recorded | Coordinate mapping between genome builds | Hinrichs et al. (2006) |

**Variant–trait associations.** Candidate SNPs were drawn from the NHGRI-EBI GWAS Catalog full associations file, which contained 1,142,122 curated associations from 6,787 publications. The Catalog curates associations reported with p < 1 × 10⁻⁵ (Sollis et al., 2023), so this published inclusion threshold limits the associations available to the study. Candidate selection applied no additional p-value threshold. An association was selected when its reported or mapped gene belonged to a domain gene list and its trait description matched one of that domain's keywords (Sections 5.3 and 5.4).

**Functional annotation resources.** Six resources supplied the five evidence layers used for prioritisation (Section 5.4):

- *Skin expression:* normalised transcript abundance (nTPM) from the Human Protein Atlas "RNA GTEx tissue gene data" file, covering 20,162 genes in 36 tissues (Uhlén et al., 2015).
- *Expression QTL:* GTEx v10 significant variant–gene pairs and eGene tables for sun-exposed skin (lower leg), non-sun-exposed skin (suprapubic) and cultured fibroblasts (GTEx Consortium, 2020). GTEx distributes only the pairs that pass its own significance threshold.
- *Protein QTL:* plasma pQTL summary statistics for 33 proteins from the deCODE study, which measured 4,907 SomaScan aptamers in 35,559 Icelanders (Ferkingstad et al., 2021).
- *Literature:* gene-level publication counts from PubMed, retrieved through the NCBI E-utilities (Sayers, 2010).
- *Pathways:* Reactome pathway membership at all hierarchy levels (Milacic et al., 2024). Gene symbols were mapped to UniProt accessions through the UniProt REST API (UniProt Consortium, 2025).

**Genotype reference panel.** LD, allele frequencies and all individual-level scores were computed in the European subset of the 1000 Genomes Project high-coverage collection (Byrska-Bishop et al., 2022). The collection comprises 3,202 individuals sequenced to 30× and called on GRCh38. Its genotypes were obtained as PLINK 2 files from the PLINK resources page. The 633 individuals of the European super-population were extracted (CEU 179, FIN 99, GBR 91, IBS 157, TSI 107), and all analyses used the 525 European-ancestry pedigree founders among them. Founder status excludes the parent–offspring relationships recorded in the pedigree, but it does not guarantee that the individuals are unrelated (Section 5.3). No variant filters were applied when the panel was prepared; quality control was applied separately in each analysis (Section 5.3). The original download could not be authenticated against an upstream checksum, so the prepared files are identified by their own checksums (Section 5.9).

**Discovery GWAS for trait-specific scores.** For each benchmark trait, signed per-allele effect estimates were taken from one discovery GWAS (Table 5.2). The study had to report the effect allele, the other allele and a signed effect estimate for the candidate SNPs. For actinic keratosis and aspartate aminotransferase, the analysis first considered did not provide signed estimates, and another analysis of the same trait was used. The sources were distributed in three forms:

- harmonised summary statistics from the GWAS Catalog, for C-reactive protein, gamma-glutamyltransferase, aspartate aminotransferase and hand grip strength;
- study releases, from FinnGen R12 for actinic keratosis (Kurki et al., 2023) and from the SCALLOP Zenodo record for IL-6 and LOX-1;
- supplementary tables of the publication, for skin colour and tanning.

The settings file of each trait records the SHA-256 checksum of the original source file and of the extract used for scoring. For skin colour and tanning, the original source is the supplementary workbook. The extract is checked against its recorded checksum before use. Two sources were not on GRCh38, and they were matched to the candidates in different directions. For skin colour and tanning, the GRCh37 effect positions were mapped to GRCh38. For IL-6 and LOX-1, the GRCh38 positions of the candidates were mapped to GRCh37 to locate the corresponding source records (Section 5.3).

The discovery cohorts do not all match the ancestry of the European reference sample. The skin colour and tanning effects come from an Iberian cohort and the actinic keratosis effects from a Finnish cohort, and the aspartate aminotransferase meta-analysis includes East Asian participants. The consequences for the comparisons are considered in Section 5.5.

*Table 5.2. Discovery GWAS used to weight the trait-specific scores.*

| Trait | Domain | Study | Cohort and ancestry | Sample size | Source build | Effect scale |
|---|---|---|---|---|---|---|
| Skin colour | Pigmentation | Farré et al. (2023) | GCAT, Iberian | 4,985 | GRCh37 | Colour category (1–5) |
| Ease of tanning | Pigmentation | Farré et al. (2023) | GCAT, Iberian | 4,973 | GRCh37 | Tanning category (0–3) |
| C-reactive protein | Inflammation | Said et al. (2022) | UK Biobank and CHARGE, European | 575,531 | GRCh38 | ln(mg/L) |
| IL-6 protein level† | Inflammation | Folkersen et al. (2020) | SCALLOP CVD-I, European | Varies by SNP‡ | GRCh37 | Standardised NPX |
| Gamma-glutamyltransferase | Oxidative stress | Pazoki et al. (2021) | UK Biobank, European | 437,194 | GRCh38 | log10(U/L) |
| LOX-1 protein level† | Oxidative stress | Folkersen et al. (2020) | SCALLOP CVD-I, European | Varies by SNP‡ | GRCh37 | Standardised NPX |
| Actinic keratosis | Genomic stability; ECM | FinnGen R12 (Kurki et al., 2023) | FinnGen, Finnish | 15,597 cases, 482,972 controls | GRCh38 | log-odds |
| Aspartate aminotransferase | Mitochondrial function | Sakaue et al. (2021) | UK Biobank and Biobank Japan, European and East Asian | 493,058 | GRCh38 | Transformed AST |
| Hand grip strength | Mitochondrial function | Schoeler et al. (2025) | UK Biobank, European | 404,112 | GRCh38 | Age-adjusted grip strength |

† Reported as a sensitivity analysis, because the discovery GWAS also supplied the data for the published benchmark score (Section 5.5).
‡ The SCALLOP CVD-I discovery cohorts included 21,758 participants overall; the sample size varies by protein and by SNP (Folkersen et al., 2020).

**Published polygenic scores.** For each benchmark trait, one published PGS was taken from the PGS Catalog (Lambert et al., 2021) as a harmonised GRCh38 scoring file (Table 5.3). Nine scores were used. The actinic keratosis score served as the benchmark for both the genomic stability and the ECM domain. The choice of benchmark traits is justified in Section 5.7, and possible sample overlap between discovery and benchmark data is considered in Section 5.5.

*Table 5.3. Published polygenic scores used as benchmarks.*

| PGS ID | Trait | Publication | Method | Variants | Weight type |
|---|---|---|---|---|---|
| PGS001897 | Skin colour | Privé et al. (2022) | Penalised regression | 15,817 | Beta |
| PGS001937 | Ease of tanning | Privé et al. (2022) | Penalised regression | 16,197 | Beta |
| PGS004335 | C-reactive protein | Jung et al. (2024) | LDpred2, infinitesimal model, HapMap3 variants | 1,059,939 | Beta |
| PGS000252 | IL-6 protein level† | Folkersen et al. (2020) | LDpred | 552,426 | Not reported§ |
| PGS004336 | Gamma-glutamyltransferase | Jung et al. (2024) | LDpred2, infinitesimal model, HapMap3 variants | 1,059,939 | Beta |
| PGS000260 | LOX-1 protein level† | Folkersen et al. (2020) | LDpred | 552,045 | Not reported§ |
| PGS020001 | Actinic keratosis | Parasuraman et al. (2026) | SBayesRC | 6,794,567 | Beta |
| PGS004721 | Aspartate aminotransferase | Truong et al. (2024) | PRSmixPlus | 1,196,185 | Beta |
| PGS002143 | Hand grip strength | Privé et al. (2022) | LDpred2 | 966,283 | Beta |

† Sensitivity analysis (Section 5.5).
§ The PGS Catalog does not report the weight type of these scores. The scoring files contain numerical weights, which were used as published.

**Perceived facial age.** For the separate perceived-age comparison (Section 5.7.1), genome-wide summary statistics for self-reported perceived age were obtained from Roberts et al. (2020). The study was a UK Biobank GWAS of 423,992 participants of European ancestry, analysed with BOLT-LMM. The summary statistics were obtained from the University of Bristol data repository and are reported on GRCh37. The phenotype and its coding are described in Section 5.7.1.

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

Describe how data are checked, filtered, cleaned, normalized, or transformed before analysis. Explain the reasons for key thresholds.

### Draft

Quality control was applied at each stage of the workflow rather than once at the start, because each stage draws on a different resource. Each stage that excludes candidates, variants or samples writes an audit table listing every excluded item with its reason:

- the association ledger and the table of multi-SNP records (Step 1);
- the reference-matching and LD status of every candidate (Step 8);
- the per-candidate effect audit (Step 10);
- the variant and sample eligibility audits of each trait (Step 11);
- the variant audits of the published scores and of the perceived-age comparison.

Corrections made to Steps 1 to 9 during development, and their effect on the number of candidates and panel SNPs, are listed in Appendix X (Section 5.9).

**Candidate extraction from the GWAS Catalog.** An association was retained only if both of the following conditions held:

- a domain gene appeared in its reported or mapped gene field. Gene symbols were matched as whole words, ignoring case.
- a domain keyword appeared in its trait description. Keywords were matched as whole words or phrases; spaces and hyphens were treated as interchangeable, and a regular plural ending was accepted. Matches inside longer words were not counted, so that, for example, "redox" does not match "thioredoxin" and "collagen" does not match "collagenase".

Requiring both conditions prevents pleiotropic genes from drawing in associations with unrelated traits. Associations without an rsID were excluded. Associations reported for several SNPs jointly, that is haplotypes and SNP–SNP interactions, were excluded from selection, because their p-value and risk allele describe the combination rather than any single variant. Such records were kept in a separate table, and a SNP listed in one was retained only if it also had a qualifying single-SNP association. Where a SNP was retained from several associations, the association with the lowest p-value was kept; invalid or missing p-values were ranked after all valid ones, and remaining ties were broken by a fixed ordering of the record fields.

The GWAS Catalog includes only associations reported with p < 1 × 10⁻⁵ (Section 5.2). Candidate extraction applied no additional p-value threshold. The GWAS p-value was retained as a separate annotation and was not combined with the biological evidence (Section 5.4).

**Annotation matching.** Gene fields listing several genes, as comma- or semicolon-separated lists or as intergenic pairs written "A – B", were split into individual symbols, and each symbol was annotated separately (Section 5.4).

- *eQTL.* Candidates were matched to GTEx variant–gene pairs on their GRCh38 position. GTEx anchors insertions and deletions one base before the Catalog coordinate, so indel positions were shifted by one base before matching. Where the Catalog reports the risk allele, it had to be the GTEx reference or alternative allele, on either strand.
- *pQTL.* Candidates were matched to the deCODE files by rsID.

**Reference matching and domain-level LD clumping.** For the domain candidate panel, candidates were matched to the reference panel by rsID. A candidate was left unresolved if:

- its rsID was absent from the panel;
- its rsID was ambiguous, because it identified more than one panel record; or
- LD could not be evaluated, because the variant was monomorphic or had no observed alleles among the 525 European-ancestry pedigree founders.

Unresolved candidates were not clumped and did not enter the domain panel. They were reported separately rather than assumed to be independent. Founder status excludes the parent–offspring relationships recorded in the pedigree, but it does not guarantee that the founders are unrelated.

For the remaining candidates, PLINK 2 computed pairwise r² from unphased genotype dosages in the founders (Chang et al., 2015). The selection of SNPs was then made in Python, separately within each domain:

- SNPs were processed in order of their within-domain rank (Section 5.4). Because tied ranks are common, ties were broken by the GWAS Catalog p-value and then by rsID.
- A SNP that had not already been removed was retained. Every lower-ranked SNP of the same domain that lay within 500 kb of it with r² ≥ 0.20 was then removed.
- SNPs of different domains were not clumped against each other, so that each domain panel is complete in itself.

If PLINK 2 did not report r² for a pair of SNPs of the same domain within the window, the run stopped rather than treating the pair as independent.

**Effect curation and allele harmonisation for the trait-specific scores.** The trait-specific scores started from the full within-domain ranking of Step 7, not from the domain candidate panel. For each benchmark trait, the effect allele, other allele and signed effect estimate of every ranked candidate present in the discovery GWAS were extracted and checked against the source (Section 5.2).

The coordinates were reconciled according to the build of each source:

- For skin colour and tanning, the GRCh37 positions of the source were mapped to GRCh38 with the UCSC hg19-to-hg38 chain (Hinrichs et al., 2006).
- For IL-6 and LOX-1, the GRCh38 positions of the candidates were mapped to GRCh37 with the hg38-to-hg19 chain, to locate the corresponding records in the source.
- The remaining sources were already on GRCh38.

In every case, the variants used for scoring were aligned to the GRCh38 reference panel. A source on another build was accepted only with a documented mapping, which recorded the mapped position and allele pair and their confirmation against the reference panel.

A variant was eligible for scoring only if all of the following held:

- its effect estimate was finite and non-zero;
- it was an autosomal single-nucleotide variant with two distinct alleles;
- its rsID identified a single reference-panel record at the expected GRCh38 position, with two single-nucleotide alleles;
- its allele pair matched the panel's alleles, directly or on the opposite strand;
- it had genotype calls and varied among the reference samples.

Palindromic (A/T and C/G) variants were excluded unless documented evidence resolved their strand, because their strand cannot be inferred from the alleles alone. Where strand evidence was documented, the allele pair had to match the panel directly.

Samples were required to have a call rate of at least 0.95 across the harmonised variants of the trait, and variants a call rate of at least 0.98 across the samples. Missing genotypes in the scores were replaced by twice the frequency of the counted allele in the reference sample.

The eligible variants were then clumped again, separately for each trait and domain, with the same window and threshold. Variants were processed in order of their within-domain rank, then their discovery p-value and then their GRCh38 identifier. Here, r² was calculated in Python as the squared correlation of the genotype dosages in the reference sample, which PLINK 2 had exported. A variant within the window of a retained variant was excluded when r² could not be calculated, as a precaution. Residual LD between retained variants of different domains of the same trait was recorded but not removed.

Because the trait-level clumping starts from the full ranking and is limited to variants with a usable effect, it can retain SNPs that are not in the domain candidate panel. This happens when a panel SNP has no effect estimate in the discovery GWAS or fails the eligibility checks: a correlated, lower-ranked SNP that was removed from the panel can then be retained for the trait.

**Score standardisation.** Each raw score was standardised by subtracting its mean in the reference sample and dividing by its standard deviation there, computed without degrees-of-freedom correction. The reference sample and the scoring sample are the same 525 founders, so every standardised score has mean 0 and standard deviation 1 in the analysed sample. Scores on different scales, and from different weighting schemes, can therefore be compared directly.

**Published polygenic scores.** Before use, the header of each scoring file had to agree with the expected values: the PGS identifier, the harmonised GRCh38 positions, the weight type recorded in the PGS Catalog and the declared number of variants. Only additive weights were accepted. A published variant was excluded if any of the following applied:

- it lacked a harmonised position;
- it was not autosomal;
- its alleles were invalid or identical, or its other allele was missing and not available from the PGS Catalog's Ensembl-based inference;
- it was a palindromic single-nucleotide variant;
- its weight was not a finite number.

Published variants were matched to the reference panel in one of two ways:

- *By rsID (six scores).* Each variant needed an rsID. Single-nucleotide variants were matched by rsID and harmonised position, allowing for the opposite strand. Insertions and deletions required an exact match of position and allele sequence.
- *By position and allele pair (actinic keratosis, aspartate aminotransferase and hand grip strength).* Each variant was matched by its harmonised position and allele pair, again allowing for the opposite strand. Where the file gave an rsID, it had to agree with the panel's. These scores were processed one chromosome at a time because of their size (Chapter 6).

In both cases, a published variant was excluded if it matched more than one panel record, or if it mapped to the same panel record as another published variant. A matched variant without any observed genotype in the reference sample was also excluded, because its missing genotypes could not be imputed. For IL-6 and LOX-1, the PGS Catalog records the weight type as "NR" (not reported), but the scoring files contain numerical weights, and these were used as published.

Before any comparison, the domain score and the published score were oriented in the same direction. Where the published score points in the opposite direction, the domain score was reversed: for skin colour, the published score increases with darker skin, and for tanning it increases as tanning becomes less ready. For hand grip strength, both scores were reversed, so that higher values mean weaker grip, the direction associated with ageing. Reversing one of the two scores changes only the sign of their correlation, not its magnitude, and reversing both leaves it unchanged.

**Perceived facial age.** The summary statistics of Roberts et al. (2020) were processed in the following order:

1. Variants with p < 5 × 10⁻⁸ were selected.
2. Variants with a duplicated or invalid identifier, invalid alleles, an invalid p-value or allele frequency, a zero or non-finite effect, an imputation quality (INFO) below 0.8, or palindromic alleles were excluded.
3. The remaining variants were mapped from GRCh37 to GRCh38 with the UCSC hg19-to-hg38 chain. Variants without a unique autosomal mapping were excluded.
4. The mapped variants were harmonised against the reference panel. They had to have a call rate of at least 0.98 and to vary among the reference samples.
5. The remaining variants were clumped at r² ≥ 0.20 within 500 kb, in order of their discovery p-value. This gave one lead variant per locus.

Each comparison was run twice: with all leads, and with the leads that overlap the SNPs of the domain removed. A lead was removed in three cases:

- it was itself one of the domain's SNPs;
- it lay within 500 kb of a domain SNP with r² ≥ 0.20; or
- it lay within 500 kb of a domain SNP whose LD with it could not be evaluated, as a precaution.

The removal reduces the agreement that follows from shared loci by construction. It does not make the comparison independent, because both scores are still derived from the same GWAS (Section 5.7.1).

**Thresholds.** The thresholds used in this section, and their purpose, are:

- *LD r² ≥ 0.20 within 500 kb,* to reduce redundancy between correlated variants. This was a project-specific choice and was not varied in a sensitivity analysis. LD estimated in European individuals does not establish redundancy in other ancestries.
- *Sample call rate ≥ 0.95 and variant call rate ≥ 0.98,* to limit missing genotypes per individual and per variant. Both values lie within the range used in genotype quality control (Anderson et al., 2010; Marees et al., 2018).
- *INFO ≥ 0.8,* to retain sufficiently well-imputed perceived-age variants. This was a project-specific choice.
- *p < 5 × 10⁻⁸,* to select genome-wide significant perceived-age leads. This is the conventional genome-wide significance threshold (Pe'er et al., 2008).

None of these values was optimised for this study.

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

Explain the procedures used to investigate the biological questions, including assumptions, parameters, and relevant references.

### Draft

Biological prioritisation assessed how much functional support each candidate SNP has for a role in skin biology. It ranked the candidates but did not remove any: a candidate without supporting evidence received the lowest score and remained in the ranking. Five evidence layers were scored on a common scale from 0 to 3 and combined into a weighted priority score, and the candidates were then ranked within their domain. The ranking was used in two later places. It set the order of LD clumping, and so determined which SNP represents each locus (Section 5.3). Three of its layers also supplied the biological weights of the trait-specific scores, described at the end of this section.

**Biological domains.** The eight domains were genomic stability, mitochondrial function, cellular senescence, inflammation, oxidative stress, barrier and epidermal maintenance, extracellular matrix (ECM) and pigmentation. Each domain was defined by a gene list of 10 to 44 genes and by a list of 9 to 14 trait keywords. Seven general skin-ageing terms, such as "photoageing" and "skin ageing", were added to the keywords of every domain. The lists are project-specific selections, compiled for this study. They were not derived from a systematic review or a validated framework, and the sources used to compile them were not documented. The complete gene lists, keywords, PubMed search terms and Reactome pathway identifiers are therefore given in Appendix Y, so that they can be checked and reused. Three genes appear in two domains: TP53 in genomic stability and cellular senescence, and IL6 and CXCL8 in cellular senescence and inflammation. Candidates were assigned to the domains as described in Section 5.3.

**Evidence layers.** Two layers describe the variant itself (eQTL and pQTL). The other three describe the genes that the GWAS Catalog maps to it (pathway membership, skin expression and literature). Table 5.4 gives the scoring rules.

*Table 5.4. Evidence layers and their scores.*

| Layer | Level | Source | 0 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|
| Pathway | Gene, domain-specific | Reactome | No human Reactome annotation, or no reviewed UniProt accession | Human annotation, but no direct or related pathway of the domain | Related pathway of the domain, no direct pathway | Direct pathway of the domain |
| eQTL | Variant | GTEx v10, three tissues | No significant variant–gene pair, or smallest p ≥ 0.05 | 10⁻⁵ ≤ p < 0.05 | 10⁻⁸ ≤ p < 10⁻⁵ | p < 10⁻⁸ |
| pQTL | Variant | deCODE, 33 proteins | No match, or smallest p ≥ 5 × 10⁻⁸ | – | 10⁻⁸ ≤ p < 5 × 10⁻⁸ | p < 10⁻⁸ |
| Skin expression | Gene | Human Protein Atlas | nTPM < 1, or no skin record | 1 ≤ nTPM < 10 | 10 ≤ nTPM < 100 | nTPM ≥ 100 |
| Literature | Gene | PubMed | 0 publications | 1–10 | 11–100 | ≥ 101 |

*p denotes the smallest p-value among all matched records. eQTL: one point is added when the SNP has a significant variant–gene pair in at least two of the three tissues, with the score capped at 3.*

- *Pathway.* Pathway membership links a gene to the mechanism of the domain, so it was scored against the domain of the SNP only. Each gene symbol was mapped to its reviewed human UniProt accession (UniProt Consortium, 2025). Isoform suffixes were removed before matching to the Reactome export (Milacic et al., 2024). The export covers all levels of the pathway hierarchy, so a gene annotated to a subpathway also counts for the pathways above it. For each domain, a small set of Reactome pathways was chosen as *direct*, describing the core process of the domain, and a second set as *related*, describing an adjacent or broader process. For example, DNA Repair and Telomere Maintenance are direct pathways of genomic stability, and DNA Replication and Cell Cycle Checkpoints are related ones. Any other human pathway annotation scores 1. This reflects that the gene has a characterised function, but not one linked to the domain. The selection of direct and related pathways is a project-specific choice (Appendix Y).
- *eQTL.* An eQTL indicates that the variant is associated with the expression of a gene in a tissue relevant to skin. The score was based on the smallest nominal p-value among the matched GTEx pairs in the three tissues (GTEx Consortium, 2020). One point was added for evidence in at least two tissues, because an association observed in more than one tissue provides additional regulatory support. The tissues may share donors and related biological processes, so they are not fully independent observations. The eQTL target gene need not be the gene that the Catalog maps to the SNP: the layer rewards a regulatory association of the variant, whatever gene it involves.
- *pQTL.* A pQTL indicates that the variant is associated with the level of a protein in plasma (Ferkingstad et al., 2021). The score was based on the smallest p-value across the 33 deCODE protein files. Unlike the GTEx files, which contain only significant pairs, these files contain summary statistics for every tested variant, so a nominal p < 0.05 in one of 33 proteins is expected by chance. Support was therefore counted only below the genome-wide significance threshold of p < 5 × 10⁻⁸ (Pe'er et al., 2008). The p-value tiers shared with the eQTL layer were applied only below this threshold, so a supported pQTL scores 2 (10⁻⁸ ≤ p < 5 × 10⁻⁸) or 3 (p < 10⁻⁸), and never 1.
- *Skin expression.* Expression in skin shows that a gene is active in the tissue of interest, although not that the variant affects it. The nTPM value for skin was binned by order of magnitude, because expression values span several orders of magnitude.
- *Literature.* For each gene, PubMed was searched for the gene symbol in the title or abstract, combined with any of 36 terms: four general skin-ageing terms and four terms from each of the eight domains (Appendix Y). The same number of terms per domain prevents a domain with a larger vocabulary from dominating the count. Publication counts are highly skewed, so they were also binned by order of magnitude.

Where a SNP maps to several genes, each gene-level layer took the highest score among them, so a SNP was credited with its best-supported gene for each layer. Different layers can therefore draw on different genes of the same SNP. Absent evidence was scored 0, whether the source was not available for the SNP or gene or was available but showed no support. The evidence tables record which of the two applies: a failed database query was recorded as a failure, not as an absence of support. A score of 0 therefore means that no supporting evidence was found under these rules. It does not show that the variant or gene lacks a biological function.

**Priority score.** For candidate $i$, the five layers were combined as

$$
S_i = 2P_i + 1.5E_i + 1.5Q_i + X_i + 0.5L_i ,
$$

where $P_i$, $E_i$, $Q_i$, $X_i$ and $L_i$ are the pathway, eQTL, pQTL, skin-expression and literature scores of the candidate, each from 0 to 3 (Table 5.4). The score therefore ranges from 0, with no supporting evidence, to 19.5, with the highest score in every layer (2 × 3 + 1.5 × 3 + 1.5 × 3 + 3 + 0.5 × 3).

The weights are exploratory methodological choices, set before the analysis. They express a prior order of preference and were not fitted to any phenotype or outcome. Pathway membership received the highest weight because it links the gene to the mechanism of the domain. The two QTL layers followed because they are molecular associations of the variant itself. A QTL association does not show that the variant acts through that gene or protein, nor that the QTL and the GWAS signal share a causal variant (Giambartolomei et al., 2014). Skin expression received a lower weight because it describes the gene, not the variant. Literature received the lowest weight because publication counts reflect research attention as well as biology and favour genes that are already well studied (Stoeger et al., 2018). No claim is made that these weights are optimal, and alternative weights were not evaluated in the sensitivity analyses.

The GWAS p-value is not part of the priority score, because p-values from traits and studies of very different sizes are not comparable measures of biological relevance. It was kept as a separate annotation and used only to break ties in the LD clumping (Section 5.3).

**Priority classes.** For description only, the candidates were sorted by priority score, from highest to lowest, with ties ordered by rsID. The first 40 % of the list, rounded up, were labelled high priority, the next 35 %, also rounded up, medium priority, and the remainder low priority. Because the labels are assigned by position, candidates with the same score at a class boundary can receive different labels. The labels refer to the global list across all domains. They do not affect panel inclusion, eligibility for the trait scores or the within-domain ranking.

**Within-domain ranking.** Candidates were ranked within their domain by priority score, from highest to lowest, using competition ranking: tied scores received the same rank, and the following rank was skipped by the number of ties. The rank was also expressed as a percentile,

$$
\text{Percentile}_i = 1 - \frac{r_i - 1}{n - 1} ,
$$

where $r_i$ is the within-domain rank of candidate $i$ and $n$ the number of candidates in its domain. The best-ranked candidates of every domain therefore have percentile 1, whatever the size of the domain, and tied candidates share a percentile. A domain with a single candidate has $n - 1 = 0$, and its candidate was assigned a percentile of 1. Ranking within domains rather than across all candidates prevents domains with more abundant annotation from filling the top of a single list. The rank reflects the relative support for a candidate within its domain. It does not establish biological validity, and it says nothing about the genetic independence of candidates, which is addressed by LD clumping (Section 5.3).

**Biological weighting of the trait-specific scores.** The priority score of Step 6 ranks candidates. Separately, Step 12 adjusts the GWAS effect sizes of the trait-specific scores using part of the same evidence. Each trait-specific score is a weighted sum of effect-allele dosages over the retained SNPs of one trait and domain (Section 5.3). Three sets of weights were applied to the same SNPs:

- GWAS-weighted: $w_i = \beta_i$
- Equal-weighted: $w_i = \operatorname{sign}(\beta_i)$
- Biologically weighted: $w_i = \beta_i(1 + \alpha k_i)$

Here, $\beta_i$ is the signed effect estimate of SNP $i$ in the discovery GWAS. $\alpha = 0.10$ is the default biological increment. $k_i$, from 0 to 3, is the number of supported evidence layers among eQTL, pQTL and skin expression. A layer counted as supported when its score was greater than 0, whatever the positive tier. A layer that was unavailable for the SNP did not count as supported.

The biological weighting preserves the direction of each effect but can change the relative magnitude of effects between SNPs, because SNPs with more supported layers gain more weight than SNPs with fewer. At the default increment, the absolute weight of a SNP increases by 10 % for each supported layer, and so by up to 30 %. Pathway and literature evidence contribute to the prioritisation but were not included in the multiplier. The increment of 0.10 is an exploratory parameter. Its influence was examined in a sensitivity analysis with increments of 0, 0.10, 0.25, 0.50 and 1.0 (Section 5.8); an increment of 0 reproduces the GWAS-weighted score. This sensitivity analysis varies only the biological increment of the trait-specific scores. The weights of the priority score were not varied.

**Assumptions.** The biological analysis rests on the following assumptions, which are revisited in the Discussion:

- *Gene mapping.* The genes that the GWAS Catalog maps to a SNP were treated as candidates for functional annotation. Mapping alone does not establish the causal gene through which a variant acts (Mountjoy et al., 2021).
- *eQTL evidence.* Associations in several tissues were taken as additional regulatory support, although the tissues may share donors and correlated biological processes.
- *pQTL evidence.* Plasma protein associations provide only indirect evidence for mechanisms in skin, and coverage is restricted to the 33 proteins analysed.
- *Literature evidence.* Publication counts may favour well-studied genes.
- *Independence of the layers.* The five layers are scored separately but may capture overlapping biological information, so their sum should not be read as five independent confirmations.
- *Interpretation.* A higher priority score indicates stronger support under the predefined scoring rules. It does not establish causality, predictive performance or clinical relevance.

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

Describe how experiments and validation are organized. Where relevant, explain data splitting, independent validation, controls, replication, and prevention of data leakage.

### Draft

**Validation strategy.** The study evaluated agreement between genetic scores, not the prediction of an outcome. All scores were computed from the genotypes of the 525 European-ancestry pedigree founders of the 1000 Genomes Project (Section 5.2). Individual-level measurements of skin ageing or of the benchmark traits were not available for these individuals. Each domain score was therefore compared with an established polygenic score for the same or a related trait, computed in the same individuals. Agreement was measured with Spearman's rank correlation across individuals (Section 5.8).

Agreement of this kind is exploratory evidence that two scoring approaches converge on part of the same polygenic signal, in the sense of convergent validity (Campbell & Fiske, 1959). It does not establish predictive accuracy, clinical validity or a causal biological mechanism. No predictive model was fitted with the reference individuals, so no training–test split was required. Predictive validation in an independent phenotyped cohort was outside the scope of this thesis.

Two kinds of check are distinguished in this chapter:

- *Computational verification* confirms that each analysis reproduces the scores and agreement values it builds on (see "Verification checks" below).
- *Validation* concerns whether the scores reflect biology or predict an outcome. The design addresses this only indirectly, through agreement with published scores.

**Use of the reference sample.** The same 525 individuals served as the reference for LD estimation, for allele frequencies and score standardisation, and as the sample in which all scores were compared. No phenotype of these individuals was used at any stage, and no effect estimate was fitted with their data. Standardisation in the same sample is a linear rescaling with a positive factor, so it leaves the rank correlations unchanged (Section 5.3). Whether any of these individuals also took part in the external discovery cohorts could not be independently verified.

**Units of comparison.** A comparison pairs one domain score with one published score. The ten comparisons cover nine traits:

- *Primary benchmark analysis:* eight comparisons on seven traits. These are skin colour and tanning (pigmentation), gamma-glutamyltransferase (oxidative stress), C-reactive protein (inflammation), actinic keratosis, and aspartate aminotransferase and hand grip strength (mitochondrial function). Actinic keratosis was evaluated separately for the genomic stability and the ECM domains, which gives two comparisons for one trait.
- *Sensitivity comparisons:* two comparisons on two traits, LOX-1 (oxidative stress) and IL-6 (inflammation). Their discovery effects and their published scores originate from the same SCALLOP meta-analysis. The shared discovery data may inflate agreement, although this need not have happened. They are therefore reported separately from the primary set.

The perceived-age comparison is separate from these ten comparisons (Section 5.7.1). The choice of benchmark traits is justified in Section 5.7.

**Internal comparators.** Each comparison was repeated with several versions of the domain score or of the published score. The weighting methods are defined in Section 5.4.

- The *GWAS-weighted* score is the conventional baseline.
- The *equal-weighted* score assesses how much the magnitudes of the effect sizes contribute to agreement, beyond the choice of SNPs and the direction of their effects.
- The *biologically weighted* score assesses whether up-weighting SNPs with functional evidence changes agreement.
- The *lead-SNP and top-k scores* assess how agreement depends on the most significant retained SNP and on increasing numbers of SNPs. The retained SNPs of each comparison were ordered by discovery p-value, and scores were built from the first k SNPs with the GWAS weights. The values of k were 1, 2, 3, 5, 10, 20 and 30, where fewer than k SNPs were not retained, and the full retained set. k = 1 is the lead-SNP score, and the full set is the GWAS-weighted score.
- The *regional decomposition* examines whether agreement is concentrated in the genomic regions surrounding the retained SNPs. The published score was divided into a regional component, its variants within ±500 kb of any retained SNP of the domain score, and the remaining variants. The GWAS-weighted domain score was correlated with each component. The analysis was repeated with a ±1 Mb window as a sensitivity analysis.
- The *biological-weight sensitivity analysis* assesses how robust the agreement of the biologically weighted score is to the choice of increment (Sections 5.4 and 5.8).

These versions do not all use the same SNPs. Within each trait–domain comparison, the three weighting methods use the same SNPs and the same individuals, so their differences reflect only the weights. The lead-SNP and top-k scores deliberately use subsets of the retained SNPs. The regional decomposition changes the variants included in each component of the published score. All comparisons use the same reference individuals.

The regional decomposition is descriptive. Agreement outside the windows does not have to be zero: LD beyond the window, population structure in the reference sample and correlated polygenic signal elsewhere in the genome can all contribute. The decomposition shows where agreement is located. It cannot resolve participant overlap, and it cannot distinguish shared biological mechanisms from shared discovery data.

**Sources of dependence and bias.** Four sources of dependence are distinguished:

- *Shared reference individuals.* The same individuals were used for LD estimation, standardisation and comparison, as described above.
- *Possible participant overlap.* The discovery GWAS of a domain score and the development cohorts of its published score may include some of the same participants (Table 5.5). Where they do, errors in the two sets of weights may be correlated, and agreement may partly reflect shared data rather than shared biology.
- *Identical discovery data.* For LOX-1 and IL-6, the domain score and the published score were both derived from the same SCALLOP summary statistics. This is why the two comparisons are reported as sensitivity comparisons.
- *No independent phenotyped cohort.* No independent cohort with phenotypes was available in which overfitting or inflated agreement could be assessed.

None of these sources can be excluded completely with the available documentation.

*Table 5.5. Possible participant overlap between discovery GWAS and published score.*

| Trait | Discovery GWAS | Published score development | Overlap |
|---|---|---|---|
| Skin colour, tanning | GCAT (Iberian) | UK Biobank | None expected from the documented cohorts |
| Gamma-glutamyltransferase | UK Biobank | UK Biobank | Possible |
| C-reactive protein | UK Biobank and CHARGE | UK Biobank | Possible |
| Actinic keratosis | FinnGen R12 | GWAS sources include FinnGen, UK Biobank, All of Us and MVP | Possible |
| Aspartate aminotransferase | UK Biobank and Biobank Japan | Trained in All of Us; combines existing scores with undocumented development cohorts | Unknown |
| Hand grip strength | UK Biobank | UK Biobank | Possible |
| LOX-1, IL-6 (sensitivity) | SCALLOP CVD-I | Same SCALLOP meta-analysis | Shared discovery data |

*Development cohorts as listed in the PGS Catalog records of the published scores (Table 5.3).*

The classification distinguishes confirmed shared discovery data (LOX-1 and IL-6) from participant overlap that is possible or unknown. The aspartate aminotransferase score was built with PRSmixPlus, which combines existing polygenic scores (Truong et al., 2024). The cohorts behind those input scores were not documented, so overlap could not be assessed. The ancestry of the discovery studies also differs in part from that of the European reference sample: the skin colour and tanning effects come from an Iberian cohort, and the aspartate aminotransferase GWAS includes East Asian participants (Section 5.2).

**Perceived-age comparison.** The domain scores and the genome-wide comparison score of the perceived-age analysis both originate from the same perceived-age GWAS (Roberts et al., 2020). A domain SNP that is itself a genome-wide lead, or is in LD with one, contributes to both scores, so part of their agreement follows by construction. The comparison was therefore repeated after removing the leads that overlap or are correlated with the domain SNPs (Section 5.3). This reduces the agreement that arises directly from shared or correlated variants. It does not make the comparison an independent validation, because both scores still derive from the same GWAS (Section 5.7.1).

**Verification checks.** Each follow-up analysis checks that it reproduces the results it builds on before it reports anything new:

- the scoring comparison reconstructs the GWAS-weighted score from the stored per-SNP contributions. The reconstructed score must agree with the pipeline's raw score within a relative tolerance of 5 × 10⁻⁶, and its agreement with the published score must match the reported value within 10⁻⁴;
- the biological sensitivity analysis reruns the scoring. The reruns must reproduce the reported agreement of the GWAS-weighted score and of the biologically weighted score at the increment of 0.10. An increment of 0 must give exactly the GWAS-weighted score;
- the regional decomposition rescores the regional component of the published score. The variants it uses must be the same as the variants within the windows in the original benchmark audit, and the reproduced domain scores must match those of the benchmark.

The remaining component of the regional decomposition was calculated by subtracting the regional component from the full published score. The two components therefore add up to the full score by construction, so the sum is not an independent check. Bootstrap settings and random seeds are described in Section 5.8, and the recording of inputs, parameters and software in Section 5.9.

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

There are three different types of comparison, and they answer different research questions.

### Draft

The comparisons examine how the prioritised variants translate into trait-specific scores, how the choice of weights influences the results, and how robust the findings are to the methodological choices tested. They comprise three types of comparison, in the order introduced in Section 5.1, and one separate comparison with perceived facial age (Table 5.6). All comparisons were computed in the same 525 individuals. Agreement was measured with Spearman's rank correlation ρ (Section 5.8), that is, as the similarity in the ranking of individuals by two genetic scores. It does not establish predictive accuracy, clinical validity or causality (Section 5.5).

The three types of comparison should not be confused with the three weighting methods (Section 5.4), which are compared within the first type. That comparison correlates each of the three versions of a domain score with the same published score. Within each trait–domain comparison, the three versions use the same SNPs and the same individuals, so differences in agreement reflect the weights alone. The comparison framework relates mainly to the second and third parts of the research question: the translation of prioritised variants into trait-specific scores, and the influence and robustness of the scoring strategies. The first part, which traits and domains have sufficient evidence, is addressed by descriptive analyses of the candidates and of the domain candidate panel, not by these comparisons.

*Table 5.6. Comparison framework.*

| Comparison type | Research question addressed | Scores or analyses compared | Evaluation measure | Section |
|---|---|---|---|---|
| 1. Weighting methods | Do alternative weighting methods change agreement with the published score? | GWAS-weighted, equal-weighted and biologically weighted domain scores, each against the same published score | Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI | 5.4, 5.8 |
| 2. Agreement with published scores | How closely do the domain scores agree with established polygenic scores? | Domain score against a PGS Catalog score for the same or a related trait; 8 primary comparisons on 7 traits | ρ with 95 % CI | 5.7, 5.8 |
| 3. Contributors and sensitivity | Which SNPs and regions contribute to agreement, and how sensitive is it to the choices tested? | Lead-SNP and top-k scores | ρ with 95 % CI; full minus lead-SNP Δρ with paired bootstrap 95 % CI | 5.5, 5.8 |
| | | Regional decomposition of the published score, ±500 kb and ±1 Mb windows | ρ with each component, with 95 % CI | 5.5, 5.8 |
| | | Biological increments 0, 0.10, 0.25, 0.50 and 1.0 | ρ with 95 % CI; Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI | 5.4, 5.8 |
| | | IL-6 and LOX-1, 2 sensitivity comparisons with shared discovery data | As for types 1 and 2 | 5.5 |
| Separate: perceived facial age | Do the domain SNPs carry signal for a phenotype related to visible ageing? | Domain scores (Step 7 ranking and Step 9 panel) against a score from the genome-wide significant leads, with all leads and after removing overlapping leads | ρ with 95 % CI; Δρ between weighting methods, with paired bootstrap 95 % CI | 5.3, 5.7.1 |

*ρ, Spearman's rank correlation; Δρ, difference in ρ; CI, confidence interval. In total, types 1 and 2 cover 10 comparisons on 9 traits.*

The regional decomposition describes where in the genome the agreement is located. It does not establish why it arises. The sensitivity analyses show how the results change under the specific alternatives tested, not robustness to other choices.

**Perceived facial age.** The separate comparison uses perceived facial age, a phenotype related to visible ageing. The original measure is self-reported perceived youthfulness (Roberts et al., 2020). The domain scores and the genome-wide comparison score both derive from this one GWAS: the domain scores apply its effects to the SNPs of each domain, and the comparison score applies them to its genome-wide significant leads. Both the ranked candidates of Step 7 and the domain candidate panel of Step 9 were evaluated. Each comparison was made with all leads and after removing the leads that overlap or are correlated with the domain SNPs. The removal reduces agreement that follows from shared variants, but it does not make the comparison an independent validation. The details are given in Section 5.7.1.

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

Identify the tools or reference approaches used for comparison and describe how you ensure comparisons are fair and reproducible.

### Draft

**Reference approaches.** Two kinds of reference were used.

- *External benchmarks* are published polygenic scores from the PGS Catalog for traits related to the domains (Table 5.3). They are established reference approaches for the selected traits, developed with genome-wide methods from many more variants than the domain scores contain.
- *Internal references* are the GWAS-weighted version of each domain score, which corresponds to conventional effect-size weighting of the same SNPs, and the lead-SNP and top-k scores derived from it (Section 5.5).

Agreement with either kind of reference measures the similarity in the ranking of individuals by two genetic scores (Section 5.6). The published scores are not a gold standard for biological validity or for the prediction of skin ageing. They describe related traits rather than the domains themselves.

**Choice of benchmark traits.** No published polygenic score measures a biological domain directly. Each domain was therefore benchmarked against a score for a trait that reflects part of its biology (Table 5.7). Only domains with eligible candidates could be evaluated.

*Table 5.7. Benchmark traits and their relevance to the domains.*

| Biological domain | Benchmark trait | PGS ID | Biological relevance | Category |
|---|---|---|---|---|
| Pigmentation | Skin colour | PGS001897 | Direct pigmentation phenotype | Primary |
| Pigmentation | Ease of tanning | PGS001937 | Direct pigmentation response to UV | Primary |
| Oxidative stress | Gamma-glutamyltransferase | PGS004336 | Glutathione metabolism; proposed marker of oxidative stress (Whitfield, 2001; Lee et al., 2004) | Primary |
| Inflammation | C-reactive protein | PGS004335 | Circulating marker of systemic inflammation (Pepys & Hirschfield, 2003) | Primary |
| Genomic stability | Actinic keratosis | PGS020001 | Lesion arising from accumulated UV-induced DNA damage (Ziegler et al., 1994; Siegel et al., 2017) | Primary |
| Extracellular matrix | Actinic keratosis | PGS020001 | Indirect: chronic UV exposure also degrades the dermal matrix (Fisher et al., 1996, 2002) | Primary |
| Mitochondrial function | Aspartate aminotransferase | PGS004721 | Indirect: one of two isoenzymes is mitochondrial (Panteghini, 1990) | Primary |
| Mitochondrial function | Hand grip strength | PGS002143 | Indirect: muscle strength is associated with mitochondrial capacity (Zane et al., 2017; Gonzalez-Freire et al., 2018) | Primary |
| Oxidative stress | LOX-1 protein level | PGS000260 | Receptor for oxidised LDL (Sawamura et al., 1997) | Sensitivity |
| Inflammation | IL-6 protein level | PGS000252 | Inflammatory cytokine signalling (Tanaka et al., 2014) | Sensitivity |

The biological specificity of these proxies varies, and none of the traits measures an ageing mechanism directly. The literature cited supports the biological relationship between trait and domain. It does not validate the trait as a proxy for the domain. The links are weakest for three proxies:

- *Actinic keratosis for the ECM domain.* The same published score serves the genomic stability and ECM domains. Its link to the extracellular matrix rests only on the shared role of chronic UV exposure, which also induces matrix-degrading enzymes in the dermis (Fisher et al., 1996). It is therefore a particularly indirect proxy for matrix biology.
- *Aspartate aminotransferase and hand grip strength for mitochondrial function.* Both are indirect and nonspecific proxies. Most circulating aspartate aminotransferase activity reflects tissue damage and the cytosolic isoenzyme, not mitochondrial function (Panteghini, 1990). Grip strength declines with age (Dodds et al., 2014) and is associated with mitochondrial capacity in skeletal muscle (Zane et al., 2017; Gonzalez-Freire et al., 2018), but it is not specific to mitochondrial function.

Agreement for these traits is interpreted with corresponding caution.

**Inclusion and exclusion.** The primary benchmark set comprises eight comparisons on seven traits. LOX-1 and IL-6 are two additional sensitivity comparisons, because their discovery effects and published scores derive from the same SCALLOP meta-analysis (Section 5.5). The perceived-age comparison is separate (Section 5.7.1). Inflammatory bowel disease was excluded from the final benchmark set, because it represents a disease outcome, whereas systemic inflammation was already represented by the circulating biomarkers C-reactive protein and IL-6.

**Conditions for comparison.** All comparisons were made under the following common conditions:

- the same 525 European-ancestry pedigree founders and the same GRCh38 genotype reference panel;
- consistent quality-control principles, with matching procedures specific to each source: by rsID or by position and allele pair, depending on the published score (Section 5.3);
- consistent alignment of effect direction before correlation;
- published numerical weights applied unchanged to the successfully matched variants, with missing genotypes imputed as for the domain scores (Section 5.3);
- the same agreement measure and the same confidence-interval methods (Section 5.8).

The domain scores and the published scores use different sets of SNPs, and their sizes differ substantially: a domain score contains the retained candidates of one trait and domain, while a published score contains up to several million variants. Within each trait–domain comparison, the three weighting methods use the same SNPs. Published variants that could not be matched to the reference panel were excluded. A reconstructed published score may therefore differ from its original version. The number of matched and used variants is reported for every score. A smaller number of excluded variants does not by itself make a benchmark more informative, because the effect depends on the weights and genomic location of the variants lost.

**Reproducibility.** Each benchmark records the checksum of the published scoring file and of the upstream scoring manifests, and stops if the reference genotypes change during scoring. The individual-level domain and published scores are stored with each benchmark, so the reported correlations can be recomputed. The recording of inputs, parameters and software is described in Section 5.9 and Chapter 6.

### 5.7.1. Comparison with perceived facial age

#### Draft

The published benchmark scores describe traits related to the domains, not skin ageing itself. A further comparison therefore used perceived facial age, a phenotype related to visible ageing, from the GWAS of Roberts et al. (2020). In that UK Biobank study, participants reported whether other people say that they look younger than their age, older than their age or about their age. The phenotype therefore represents self-reported perceived youthfulness, not a measurement of biological skin ageing. In the released summary statistics, the responses are coded 1 (younger), 0.5 (about the same age) and 0 (older). Effects are given as log odds ratios per effect allele. Higher scores therefore correspond to a younger perceived appearance.

Two kinds of score were constructed from these summary statistics, both in the same 525 individuals:

- *A genome-wide comparison score* from the genome-wide significant, LD-clumped lead variants, weighted by their reported effects (Section 5.3).
- *Domain scores* that apply the perceived-age effects to the SNPs of each domain. They were built with the same procedure as the trait-specific scores (effect curation, eligibility, LD clumping and standardisation; Section 5.3) and with the three weighting methods (Section 5.4).

The domain scores were evaluated for two candidate sets: the full Step 7 ranked candidates, which also underlie the trait-specific scores, as the primary analysis, and the Step 9 domain candidate panel as an additional comparison. Each domain score was compared with the genome-wide score by Spearman's rank correlation, with the intervals described in Section 5.8. Domains without eligible candidates could not be compared.

Both score constructions originate from the same discovery GWAS. A domain SNP that is itself a genome-wide lead, or is correlated with one, contributes to both scores, so part of their agreement follows by construction. Each comparison was therefore repeated with a comparison score from which the leads that overlap or are correlated with the domain SNPs had been removed (Section 5.3). This removal reduces agreement that arises directly from shared or correlated variants. Agreement after overlap removal was examined to assess whether the correlation persisted beyond directly shared or closely correlated lead variants. It does not establish independent genetic evidence, predictive validity or biological causality.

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

Define the performance measures and statistical tests used. Explain uncertainty estimates, significance thresholds, and multiple-testing corrections where applicable.

### Draft

**Agreement measure.** Agreement between two scores was measured by Spearman's rank correlation coefficient, ρ, across the 525 individuals. ρ is the Pearson correlation of the ranks of the two scores, with tied values given the average of the ranks they occupy. The comparisons ask whether two genetic scores rank individuals similarly (Section 5.6). A rank-based measure suits this question for three reasons:

- the scores compared are on different scales and need not be linearly related;
- scores built from few SNPs take few distinct values, so they contain many tied values and are far from normally distributed;
- ρ depends only on the order of the individuals, which is the property being compared.

Standardisation (Section 5.3) subtracts a constant and divides by a positive constant, so it preserves the ranking of individuals and leaves ρ unchanged. A high ρ shows that two scores rank the reference individuals similarly. It does not establish predictive accuracy, clinical validity or a causal role of the variants (Section 5.5). Where a score was constant across individuals, ρ is undefined, and no estimate was reported.

**Confidence interval for ρ.** The primary 95 % confidence interval was computed on the Fisher z scale, with the variance proposed by Bonett and Wright (2000) for Spearman's ρ:

$$
z = \operatorname{atanh}(\hat{\rho}) ,
$$

$$
SE = \sqrt{\frac{1 + \hat{\rho}^2/2}{n - 3}} ,
$$

$$
CI_{95\%} = \tanh\left(z \pm 1.96 \times SE\right) ,
$$

where $\hat{\rho}$ is the observed rank correlation, $z$ its Fisher transformation, $SE$ the approximate standard error of $z$, $n = 525$ the number of individuals, and 1.96 the 97.5th percentile of the standard normal distribution (1.959964 in the implementation). On the z scale the sampling distribution is approximately normal. Transforming the limits back keeps the interval within −1 and 1, and the interval is asymmetric around $\hat{\rho}$ whenever $\hat{\rho} \neq 0$. The Bonett–Wright variance is slightly larger than the variance $1/(n-3)$ used for Pearson's correlation. The interval is an approximation that relies on a sufficiently large sample. Its accuracy may be lower for scores built from one or a few SNPs, in which many individuals share the same value. A percentile bootstrap interval was therefore calculated as a complementary estimate (Efron & Tibshirani, 1993).

**Bootstrap procedure.** The bootstrap estimates the sampling variability of ρ by repeatedly drawing new samples from the observed individuals (Table 5.8). In each replicate, 525 individuals were drawn with replacement from the 525 in the reference sample, so that some individuals appear more than once and others not at all. The scores of the drawn individuals were ranked again within the replicate, and ρ was computed from these ranks. The 2.5th and 97.5th percentiles of the replicate values formed the 95 % interval.

*Table 5.8. Bootstrap settings.*

| Parameter | Value |
|---|---|
| Replicates | 10,000 |
| Resampling unit | Individual |
| Sampling procedure | With replacement |
| Sample size per replicate | 525 |
| Pairing | The same drawn individuals for all scores within a comparison |
| Confidence level | 95 % |
| Interval limits | 2.5th and 97.5th percentiles of the replicate values |
| Random seed | 20261207, with a new generator for each comparison |
| Undefined replicates | Excluded before the percentiles were taken |

Within a comparison, every score compared with the same published score was evaluated on the same drawn individuals in each replicate. The replicates are therefore paired across the weighting methods, and likewise across the lead-SNP and full scores and across the biological increments. For each comparison, a new random-number generator was initialised with the same fixed seed. The intervals of a comparison therefore do not depend on the order in which the comparisons were processed or on which other comparisons were run. Because all comparisons use the same 525 individuals, they also share the same sequence of drawn samples, so the intervals of different comparisons are not based on independent resamples. A replicate correlation is undefined when the resampled values of a score are all equal. Such replicates were excluded before the percentiles were calculated.

The bootstrap does not require the sampling distribution of ρ to be normal, but it is not free of assumptions. It treats the 525 individuals as independent draws from the population they represent, and its accuracy depends on the sample size and on the shape of the sampling distribution.

**Differences between weighting methods.** The GWAS-weighted score served as the baseline. The equal-weighted and biologically weighted scores were compared with it through the difference

$$
\Delta\rho = \rho_{\mathrm{method}} - \rho_{\mathrm{GWAS\text{-}weighted}} ,
$$

where $\rho_{\mathrm{method}}$ is the rank correlation of the equal-weighted or biologically weighted score with the published score, and $\rho_{\mathrm{GWAS\text{-}weighted}}$ that of the GWAS-weighted score with the same published score. A positive Δρ indicates higher agreement with the published score than the baseline, and a negative Δρ lower agreement. The point estimate is the difference in the full sample.

The two correlations are calculated in the same individuals against the same published score, so they are statistically dependent. Their separate confidence intervals therefore do not give a valid interval for the difference. The interval for Δρ was calculated with a paired bootstrap: in each replicate, both correlations were computed from the same drawn individuals and their difference was taken. The 2.5th and 97.5th percentiles of these differences formed the 95 % interval.

When all SNPs of a domain score have the same biological multiplier (Section 5.4), the biologically weighted score is a constant positive multiple of the GWAS-weighted score. The two scores then rank individuals identically, so Δρ = 0 by construction, in the full sample and in every replicate.

**Statistical measures by analysis.** Table 5.9 lists the measures reported for each analysis. The design of the analyses is described in Sections 5.5–5.7.

*Table 5.9. Statistical measures by analysis.*

| Analysis | Statistical measures |
|---|---|
| Main benchmark comparisons | ρ of each weighting method with the published score, with Fisher-z and percentile bootstrap 95 % CIs |
| Weighting-method comparisons | Δρ of the equal-weighted and biologically weighted scores relative to the GWAS-weighted score, with paired bootstrap 95 % CIs |
| Lead-SNP comparison | ρ of the lead-SNP score and of the full GWAS-weighted score, each with Fisher-z and bootstrap 95 % CIs; $\Delta\rho_{\mathrm{full-lead}}$ with paired bootstrap 95 % CI |
| Top-k analysis | ρ of each top-k score, with Fisher-z 95 % CI |
| Regional decomposition | ρ of the GWAS-weighted score with the full published score and with its regional and outside components, each with Fisher-z 95 % CI |
| Biological-weight sensitivity | ρ at each increment, with Fisher-z 95 % CI; Δρ relative to the GWAS-weighted score, with paired bootstrap 95 % CI |
| Perceived-age comparison | ρ of each weighting method, domain and candidate set, before and after overlap removal, with Fisher-z and bootstrap 95 % CIs; Δρ of the equal-weighted and biologically weighted scores relative to the GWAS-weighted score, with paired bootstrap 95 % CIs |

For the lead-SNP comparison, the difference

$$
\Delta\rho_{\mathrm{full-lead}} = \rho_{\mathrm{full}} - \rho_{\mathrm{lead}}
$$

was calculated, where $\rho_{\mathrm{full}}$ is the rank correlation of the full GWAS-weighted domain score with the published score, and $\rho_{\mathrm{lead}}$ that of the score built from the lead SNP alone (Section 5.5). It measures the change in agreement when the remaining retained SNPs are added to the lead SNP. Its interval was calculated with the paired bootstrap described above. A difference between two correlations is not a proportion of explained variance or of genetic information.

**Interpretation of uncertainty.** The analyses were exploratory. Estimates were reported with 95 % confidence intervals, without adjustment for multiple comparisons. Findings were interpreted with consideration of effect magnitude, statistical uncertainty and the number of comparisons performed. No hypothesis tests were carried out, and no p-values were calculated for the score-agreement comparisons. The GWAS p-values used in this study come from the discovery studies and served only to select and order variants (Sections 5.3–5.5).

For orientation, at $\hat{\rho} = 0$ and $n = 525$ the Fisher-z interval extends about 0.086 on either side of zero. This figure describes the precision of a single estimate. It is not a detection threshold or a minimum detectable effect.

Whether an interval includes zero was determined from the unrounded values. Where rounding to three decimal places would obscure this, more decimal places were reported. Interval limits that lie very close to zero were described with caution, because their position relative to zero can depend on the random resampling. Conclusions were not based solely on whether an interval includes zero, and marginal differences around zero were not taken as evidence for or against a difference.

**Assumptions and limitations.** Both interval methods treat the 525 individuals as independent observations. Founder status excludes the parent–offspring relationships recorded in the pedigree, but it does not guarantee that the individuals are genetically unrelated (Section 5.3). The individuals also come from five European populations (CEU, FIN, GBR, IBS and TSI), and differences in allele frequency between them can contribute to covariation between two scores. Relatedness and population structure can violate the independence assumption, in which case the intervals may not have their nominal coverage. The direction and size of any such effect were not assessed. The sample of 525 individuals limits the precision with which small correlations can be estimated. Tied ranks and discrete score distributions can reduce the accuracy of both the Fisher-z approximation and the bootstrap percentiles. Finally, the intervals reflect only the uncertainty from sampling individuals. Uncertainty in the GWAS effect estimates, in the published weights and in the selection of variants is not propagated through the bootstrap.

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

Describe relevant approvals, privacy protections, access restrictions, and licences. Explain how code, data, parameters, and software environments are recorded or shared.

### Draft

**Ethics and privacy.** No new participant data were collected for this study, and no individual-level phenotype measurements were used. The study did, however, use existing individual-level genotype data: the openly released genotypes of the 1000 Genomes Project (The 1000 Genomes Project Consortium, 2015; Byrska-Bishop et al., 2022). Individual genetic scores were calculated from the genotypes of the 525 European-ancestry pedigree founders of this collection (Section 5.2). These individuals were identified only by their publicly available sample identifiers. According to the project's sample collection principles, participants consented to the public release of their data, without individual identifiers or medical information, for use by researchers worldwide (IGSR, 2015). All other inputs were summary-level association data, published polygenic scores or annotation resources.

The genetic scores were calculated for research purposes only, to compare scoring methods in a reference sample. They were not interpreted for any individual, have not been clinically validated, and were not used for diagnosis or any other clinical purpose. Because they are derived from individual genotypes, they are treated as individual-level derived data. [Ethics: whether this use of the 1000 Genomes data required ethics approval or a formal exemption under the applicable institutional requirements is to be confirmed.]

**Data access and terms of use.** The resources and their provenance are listed in Table 5.1. Their access and reuse conditions differ (Table 5.10). Most resources can be downloaded or queried without registration. The FinnGen summary statistics are released after an online request, and the deCODE files are downloaded through a form on the provider's website. Some resources are released under a standard open licence. Others are governed by provider-specific terms of use, which in some cases add conditions set by the original data owners. The conditions in Table 5.10 are those published by the providers at the time of writing. The terms in force when the files were obtained were not recorded and may have differed. Each resource was cited as its provider requests. The licences of these external resources are separate from the software licence of the project code (Section 5.9.1).

*Table 5.10. Access and reuse conditions of the external resources, as published by the providers.*

| Resource | Access | Terms stated by the provider |
|---|---|---|
| GWAS Catalog, including discovery summary statistics obtained through it | Open download | EMBL-EBI Terms of Use, with attribution expected; summary statistics released under CC0 unless otherwise stated (GWAS Catalog, 2026) |
| Human Protein Atlas | Open download | CC BY 4.0 (Human Protein Atlas, 2026) |
| GTEx v10 QTL tables | Open-access tier of the GTEx Portal; individual-level GTEx data are available only through controlled access | [Portal terms not verified] |
| deCODE pQTL summary statistics | Download through a form on the provider's website | [Terms not verified] |
| PubMed, through NCBI E-utilities | Public web service | NCBI usage policies, including request-rate limits; NCBI places no restrictions on the use of the data it holds, but third-party rights may apply (NCBI, 2026) |
| UniProt REST API | Public web service | CC BY 4.0 (UniProt Consortium, 2026) |
| Reactome | Open download | Data released under CC0 (Reactome, 2026) |
| 1000 Genomes Project high-coverage collection | Open access, without embargo; obtained as PLINK 2 files from the PLINK resources page | EMBL-EBI Terms of Use; reuse conditions vary between data collections; citation required (IGSR, 2026) |
| PGS Catalog scoring files | Open download | EMBL-EBI Terms of Use, plus any score-specific terms set by the authors (PGS Catalog, 2026) |
| FinnGen R12 summary statistics | Released after an online request | FinnGen terms of usage: free use by the scientific community, with acknowledgement and citation; not intended as a basis for product development, marketing or health-related claims (FinnGen, 2026) |
| SCALLOP CVD1 summary statistics | Open download from Zenodo | CC BY 2.0 (Folkersen, 2020) |
| Perceived-age summary statistics, University of Bristol data repository | Open download | CC BY 4.0 (Haworth, 2020) |
| UCSC liftOver chain files | Open download | [Terms not verified] |

The raw input files are not included in the code repository. The main reason is their size; for the resources accessed through a request or form, redistribution conditions were also not established. The repository does contain small derived extracts, such as the curated effect sizes of the trait-specific scores and the evidence tables of Steps 2 to 5 (Section 5.9.1). [Data redistribution: whether the provider terms permit these extracts to be shared, in particular for deCODE and FinnGen, is to be confirmed.] The perceived-age publication is Roberts et al. (2020), and the summary statistics are cited as the deposited dataset (Haworth, 2020).

**Traceability and reproducibility.** Three levels are distinguished here. *Traceability* means that the recorded inputs, settings and processing steps that produced a result can be identified. *Computational reproducibility* means that the reported results can be recreated from the same inputs with the same software. *Scientific replication* means that the findings are evaluated in independent data. The measures below support traceability and, within the limits stated at the end of this section, computational reproducibility. Scientific replication was outside the scope of the study (Section 5.5).

Many intermediate files are identified by SHA-256 checksums. A checksum is a fixed-length fingerprint of the exact content of a file: any change to the file changes the checksum. Recorded checksums allow a later run to confirm that it uses identical files and allow a step to reject an input that has changed since it was recorded. The checksums in this study were calculated locally from the files as they were used. They show that a file has not changed since it was recorded, but they do not show that it matches the provider's original release, which would require a checksum published by the provider. In particular, no upstream checksum or download record was available for the original 1000 Genomes download, so its exact release could not be authenticated (Section 5.2). The prepared European reference panel is identified by locally recorded SHA-256 checksums of its three genotype files. Not every original input has a recorded checksum: the raw files used in Steps 2 to 5 do not, and the PubMed and UniProt queries are identified only by the values stored in the results.

What is recorded differs between the stages of the pipeline (Table 5.11). The implementation of the manifests and of the checks between steps is described in Chapter 6 (Sections 6.3 and 6.4).

*Table 5.11. Records kept for traceability, by pipeline stage.*

| Pipeline stage | Records kept |
|---|---|
| Steps 1–7 | The result table of each step. Step 1 records the SHA-256 checksum of the GWAS Catalog file in its association ledger. Steps 1 to 7 write no manifest. |
| Step 8 | A manifest with the checksum of the Step 7 ranked table, the LD settings, the PLINK command and version, the reference sample identifiers and the checksums of the reference genotype files |
| Step 9 | A report that records the checksum of its Step 8 input and confirms that the Step 8 manifest was verified |
| Steps 10–13 | A manifest for each stage, with checksums of its inputs and outputs. Each stage verifies the records of the stages it builds on before use |
| Published-score benchmarks | A manifest with the checksum of the scoring file, the reference checks, the exclusion counts and the PLINK commands, and an audit of the matching of each published variant |
| Follow-up analyses | A manifest for each analysis, with its parameters, random seed, input and output checksums and, where recorded, the versions of the libraries used |

**Parameters and random seeds.** The domain definitions, the scoring thresholds and the weights of the priority score are defined in the pipeline's configuration module (`pipeline/config.py`). The trait-specific settings of the scores are stored in one JSON file per trait. Further analysis parameters are defined as named constants in the code or as command-line arguments with recorded defaults, and the values used are written to the manifests. All bootstrap analyses used the fixed seed 20261207, with a separate random-number generator initialised for each comparison (Section 5.8).

**Software and dependencies.** The documented environment for the reported analyses comprised Python 3.13.7 and PLINK v2.0.0-a.7.10 (Chang et al., 2015), with the Python libraries pandas, NumPy, PyArrow, Matplotlib and Requests (Section 6.5). The PLINK version is recorded in every manifest that involves PLINK, and some analysis manifests also record the exact versions of individual libraries. The Python dependencies are specified as version ranges in the requirements file and the package metadata. NumPy is listed explicitly. No complete lock file of exact versions and no container image were kept for the original analysis, so an installation made later may receive different versions within the specified ranges (Sections 6.5 and 6.8).

**Automated testing.** The code is covered by 433 automated tests that use small synthetic data sets, built inside the tests or written by hand in the formats of the real resources with invented values. The tests run automatically on Python 3.10, 3.11 and 3.12 for every push to the main branch and every pull request that targets it. Python 3.13, which produced the reported results, is not part of this automated environment. Tests that require PLINK 2 are skipped when it is not installed, as in the automated runs, and test coverage was not measured. Passing tests show that the code behaves as specified on these test data. They do not establish the scientific validity of the results or their complete reproducibility (Section 6.7).

**Audit trails and corrections.** The exclusions made by the main selection steps are recorded in audit tables, together with their reasons. These include the candidate-panel audit of Step 9, the eligibility and sample-quality audits of each trait-specific score, and the variant-matching audits of the published-score benchmarks (Section 5.3). The large benchmark matching audits are kept locally and are not part of the repository (Section 5.9.1). Methodological corrections made during development are recorded in a correction log. For each correction, it describes the change, the affected steps and outputs, and the Git commit at which the earlier results can be found. The corrections are summarised in Appendix X.

**Limitations.** Several aspects of the analysis cannot be reproduced exactly:

- release versions and retrieval dates were not recorded for several resources (Table 5.1);
- the original 1000 Genomes download could not be authenticated against an upstream checksum;
- resources queried at run time, such as PubMed and UniProt, change over time, so a new query can return different values from those stored in the results;
- the Python dependencies are specified as version ranges, without a complete lock file;
- the full analysis requires several documented commands rather than a single reproduction script (Section 6.8);
- the environment of the automated tests differs from the local environment that produced the reported results.

The recorded inputs, settings and checksums therefore support the traceability of each result, but they do not guarantee that every result can be recreated exactly.

### 5.9.1. Data and code availability

#### Draft

The code, configuration files and results are held in a Git repository at https://github.com/michelepfister/skin-ageing-polygenic-scores. At the time of writing, the repository is private. [Repository access: to be decided before submission, either public release or access for the examiners.] The package metadata (`pyproject.toml`) declares the MIT licence for the project code, but the repository does not yet contain a separate licence file. [Licence file: to be decided.] No release tag, archived version or DOI exists yet. The package version number, 1.0.0, is not linked to a specific commit and therefore does not identify the thesis version on its own. The version used for this thesis is [release tag or commit, and DOI if archived].

The repository includes:

- the pipeline and analysis source code, with the automated tests and their small synthetic test data;
- the configuration module and the trait-specific settings;
- the curated effect extracts used for the trait-specific scores;
- the result tables of Steps 1 to 9, including the ranked candidates and the final candidate panel;
- the checkpoints of Steps 10 to 13 for each trait, including the individual genetic scores of the 525 reference individuals under their public sample identifiers;
- the benchmark agreement tables and the tables of the follow-up and sensitivity analyses, with their manifests;
- the available manifests and exclusion audits, except the large benchmark matching audits;
- the summary figures of the benchmark and follow-up analyses, in PNG and PDF format;
- the script that prepares the European reference panel, the list of selected samples, its validation counts and the locally recorded checksums of the prepared genotype files.

Several locally generated files are excluded from the repository by its ignore rules. They include the LD working files of Step 8, the variant-matching audits of the benchmarks and most of the per-trait figures of Step 13, which are PDF files. These files can be regenerated with the documented commands (Section 6.8).

To reproduce the analysis, the following resources must be obtained separately from the sources in Table 5.1: the GWAS Catalog associations file, the Human Protein Atlas expression table, the GTEx eQTL tables, the deCODE pQTL files, the Reactome mapping file, the 1000 Genomes genotypes, the PGS Catalog scoring files, the perceived-age summary statistics and the UCSC chain file. The full discovery GWAS summary statistics are needed only to regenerate the curated effect extracts. PubMed and UniProt are queried at run time, and the values used in the reported analysis are stored in the result tables. Local copies of the raw files can be compared with the checksums recorded in the manifests, where such checksums exist (Table 5.11).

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
