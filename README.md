# Skin Ageing Polygenic Scores

An integrative pipeline for prioritising variants across eight biological
domains related to skin ageing and longevity. The default run builds a candidate
panel in Steps 1–9. Optional Steps 10–13 build trait-specific genetic scores
and compare them with published polygenic scores.

## Main results

* **Candidate panel.** Of 267 ranked SNPs, 141 are LD-independent and form the
  final panel, spread over six of the eight domains: genomic stability (51),
  pigmentation (41), oxidative stress (20), inflammation (16), mitochondrial
  function (10) and extracellular matrix (3). No GWAS Catalog association
  passed the filters for cellular senescence or barrier and epidermal
  maintenance. See the [Step 9 report](results/09_final_candidate_panel_report.txt).
* **Agreement with published scores.** Across nine traits in 10 comparisons in
  525 European reference samples, the GWAS-weighted scores agree best for
  pigmentation (Spearman ρ = 0.38 for ease of tanning and 0.33 for skin colour)
  and C-reactive protein (0.17). The other seven range from −0.03 to 0.08. See
  the [benchmark summary with confidence intervals](results/thesis_figures/benchmark_summary_ci.tsv).
* **Weighting.** Biological weighting changes agreement by less than 0.03 in
  every comparison, whatever the size of the biological weight. Equal
  weighting agrees less well than GWAS weighting where agreement is clearest:
  by 0.12 for C-reactive protein, 0.06 for tanning and 0.03 for skin
  colour. In 8 of 10 comparisons, the single
  strongest SNP agrees about as well as the full panel.
* **Where agreement comes from.** Agreement is concentrated in the regions
  around the retained SNPs. Within ±500 kb of them it reaches ρ = 0.22–0.58 in
  six comparisons. For the rest of each published score it is near zero in
  all 10. The panels cover only a small part of genome-wide scores, which is
  why their overall agreement is low.

These are exploratory scores in a small reference sample. See
[follow-up analyses](#follow-up-analyses) for the outputs behind the last two
points.

## Repository layout

| Folder | Contents |
| --- | --- |
| [`pipeline/`](pipeline/) | Steps 1–13, the benchmark tool and the perceived-age comparison |
| [`scripts/`](scripts/) | Standalone analyses: thesis figures, sensitivity, strongest SNP, regional overlap |
| [`data/`](data/) | Per-trait settings and effect extracts (raw databases are not included) |
| [`results/`](results/) | Checked-in pipeline outputs, scores, benchmarks and figures |
| [`docs/`](docs/) | Methodology and output documentation for each stage |
| [`tests/`](tests/) | Fixture-based test suite |

## Pipeline steps

| # | Methods section                          | Script                                                                    | Output                                           |
| - | ---------------------------------------- | ------------------------------------------------------------------------- | ------------------------------------------------ |
| 1 | 2.1 Filter GWAS Catalog                  | [`pipeline/filter_gwas_catalog.py`](pipeline/filter_gwas_catalog.py)     | `results/01_filtered_gwas_snps.tsv`            |
| 2 | 2.2 Skin expression evidence             | [`pipeline/skin_expression.py`](pipeline/skin_expression.py)             | `results/02_skin_expression_scores.tsv`        |
| 3 | 2.3 GTEx eQTL / deCODE pQTL evidence     | [`pipeline/eQTL_pQTL.py`](pipeline/eQTL_pQTL.py)                         | `results/03_eqtl_pqtl_evidence.tsv`            |
| 4 | 2.4a Literature evidence (PubMed)        | [`pipeline/literature_evidence.py`](pipeline/literature_evidence.py)     | `results/04_literature_evidence.tsv`           |
| 5 | 2.4b Pathway evidence (Reactome)         | [`pipeline/pathway_evidence.py`](pipeline/pathway_evidence.py)           | `results/05_pathway_evidence.tsv`              |
| 6 | 2.5 SNP priority score                   | [`pipeline/snp_priority_score.py`](pipeline/snp_priority_score.py)       | `results/06_snp_priority_score.tsv`            |
| 7 | Within-domain normalisation and ranking  | [`pipeline/domain_ranking.py`](pipeline/domain_ranking.py)               | `results/07_domain_normalized_ranked_snps.tsv` |
| 8 | Biology-aware LD clumping within domains | [`pipeline/ld_clumping.py`](pipeline/ld_clumping.py)                     | `results/08_domain_ld_clumped_snps.tsv`        |
| 9 | Final candidate-panel assembly and QC    | [`pipeline/final_candidate_panel.py`](pipeline/final_candidate_panel.py) | `results/09_final_candidate_panel.tsv`         |

Step numbers are used throughout this README; the Methods column gives the
matching thesis section.

* **Steps 6–7** keep every SNP. Step 6 computes `SNP_PRIORITY_SCORE`. Step 7
  adds `DOMAIN_RANK`, `DOMAIN_PERCENTILE` and `DOMAIN_SIZE` within each
  `PRIMARY_DOMAIN`. See the [scoring formula, tie and missing-score rules](docs/biological_prioritization.md).
* **Step 8** clumps LD within each domain using PLINK 2 genotype correlation
  (by default r² ≥ 0.20 within 500 kb). When two SNPs are redundant it keeps
  the one ranked higher biologically. SNPs that are missing, ambiguous or
  unevaluable in the reference are marked unresolved, not dropped. See the
  [LD clumping method, statuses and QC](docs/ld_clumping.md).
* **Step 9** builds the panel from the Step 8 retained SNPs only, with no
  further biological cutoff or per-domain quota. A full audit keeps every
  input SNP traceable. See the [panel policy and outputs](docs/final_candidate_panel.md).

The candidate panel supports downstream score development; it is not a finished
polygenic score, and `SNP_PRIORITY_SCORE` is not an effect-size weight.
Trait-specific scoring (Steps 10–13) starts again from the full Step 7 table,
checks phenotype-specific effects and applies its own eligibility checks and LD
clumping for each trait. See the [scoring and benchmark workflow](#trait-specific-genetic-scores-and-benchmarks).

The domain gene and keyword lists, SNP priority weights and default LD
thresholds are defined in [`pipeline/config.py`](pipeline/config.py).

## Requirements

* Python 3.10+
* [PLINK 2](https://www.cog-genomics.org/plink/2.0/) for Steps 8, 11 and 12 and
  for running published-PGS benchmarks. Check `plink2 --version` or set
  `GWAS_PIPELINE_PLINK2` (or `PLINK2`) to the executable path.
* The prepared EUR GRCh38 reference files described below for LD and genotype scoring.
* The raw input databases (see below) - **not included in this repository**
  because they are far too large and/or subject to third-party redistribution
  terms.

## Setup

Check `python3 --version` before creating the environment. Use Python 3.10 or
newer.

```bash
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements-dev.txt   # includes runtime deps + pytest/ruff
```

Or simply:

```bash
make install-dev
```

## Input data

Place the following files/folders under `data/` at the repository root (this
matches the default `pipeline/config.py` paths; override with the environment
variables below if you keep the data elsewhere):

```
data/
  gwas-catalog-download-associations-v1.0-full.tsv   # NHGRI-EBI GWAS Catalog, full associations download
  rna_tissue_gtex.tsv                                # Human Protein Atlas, "RNA GTEx tissue gene data"
  GTEx_eQTL/                                        # extracted from GTEx_Analysis_v10_eQTL.tar
    Skin_Sun_Exposed_Lower_leg.v10.eQTLs.signif_pairs.parquet
    Skin_Not_Sun_Exposed_Suprapubic.v10.eQTLs.signif_pairs.parquet
    Cells_Cultured_fibroblasts.v10.eQTLs.signif_pairs.parquet
    Skin_Sun_Exposed_Lower_leg.v10.eGenes.txt.gz        # gene symbols for eQTL target genes
    Skin_Not_Sun_Exposed_Suprapubic.v10.eGenes.txt.gz
    Cells_Cultured_fibroblasts.v10.eGenes.txt.gz
  pQTL/
    <SeqId>_<SomaId>_<GENE>_<protein_name>.txt.gz     # one file per protein, deCODE genetics
  Reactome/
    UniProt2Reactome_All_Levels.txt
```

Sources:

* GWAS Catalog: https://www.ebi.ac.uk/gwas/docs/file-downloads
* Human Protein Atlas RNA GTEx tissue data: https://www.proteinatlas.org/about/download
* GTEx eQTL significant-pairs and eGenes files (from the `GTEx_Analysis_v10_eQTL.tar` archive): https://www.gtexportal.org/home/downloads/adult-gtex/qtl
* deCODE genetics pQTL summary statistics: https://www.decode.com/summarydata/
* Reactome UniProt2Reactome mapping file: https://reactome.org/download-data

Override any path with an environment variable instead of moving the data:

```bash
export GWAS_PIPELINE_DATA_DIR=/path/to/databases/data
# or set individual paths:
export GWAS_PIPELINE_GWAS_CATALOG_FILE=/path/to/gwas-catalog-download-associations-v1.0-full.tsv
export GWAS_PIPELINE_RNA_TISSUE_FILE=/path/to/rna_tissue_gtex.tsv
export GWAS_PIPELINE_GTEX_EQTL_DIR=/path/to/GTEx_eQTL
export GWAS_PIPELINE_PQTL_DIR=/path/to/pQTL
export GWAS_PIPELINE_REACTOME_FILE=/path/to/Reactome/UniProt2Reactome_All_Levels.txt
```

Step 4 (literature evidence) and Step 5 (pathway evidence) call public web
APIs (NCBI E-utilities and UniProt REST) and therefore require internet
access. Results are cached under `.cache/` so repeated runs do not
re-query the same gene twice. An optional `NCBI_API_KEY` environment
variable raises the PubMed rate limit from 3 to 10 requests/second.

### EUR GRCh38 reference panel

Step 8 and the scoring workflow use a European GRCh38 reference panel, kept
outside Git. The preparation script writes it to:

```text
European GRCh38 reference panel/output/1000G_EUR_hg38.pgen
European GRCh38 reference panel/output/1000G_EUR_hg38.pvar
European GRCh38 reference panel/output/1000G_EUR_hg38.psam
```

The prepared panel contains 633 EUR individuals, including 525 pedigree
founders, selected from the 3,202-sample GRCh38 dataset. The observed source
metadata is consistent with the high-coverage expansion of 1000 Genomes Phase 3,
rather than the original 2,504-sample Phase 3 release. Exact historical download
checksums were not available. See [reference provenance and reproduction](<European%20GRCh38%20reference%20panel/output/README.md>)
before describing this panel in the thesis. Rebuild after obtaining the listed
raw inputs with:

```bash
bash "European GRCh38 reference panel/prepare_1000G_EUR.sh"
```

Step 8 reads the panel from `output/` by default; set
`GWAS_PIPELINE_LD_REFERENCE_PREFIX=/path/to/1000G_EUR_hg38` (without the file
extension) to use another location. The trait eligibility settings
(`data/*/…eligibility.json`) read the same three files from
`European GRCh38 reference panel/input/`, and the checked-in Step 11 records
cite that path. The settings are left unchanged because each Step 11 run
records their checksum. After preparing the panel, link the files into
`input/`:

```bash
cd "European GRCh38 reference panel"
for ext in pgen pvar psam; do ln -s "../output/1000G_EUR_hg38.$ext" input/; done
```

## Running the pipeline

### Candidate panel (Steps 1–9)

Run all of Steps 1–9:

```bash
python run_pipeline.py
```

With no `--domains` argument, Step 1 evaluates all eight configured longevity
domains. A targeted run can select one or more domains explicitly:

```bash
python run_pipeline.py --domains genomic_stability cellular_senescence
python run_pipeline.py --domains oxidative_stress
```

Run (or re-run) a subset of steps with `--start-from` and `--stop-after`.
Steps 6–9 need no network access:

```bash
python run_pipeline.py --start-from 3 --stop-after 3   # Step 3 only
python run_pipeline.py --start-from 6 --stop-after 7   # Steps 6–7 from the evidence snapshots
python run_pipeline.py --start-from 8 --stop-after 8   # Step 8 from the Step 7 snapshot
python run_pipeline.py --start-from 9 --stop-after 9   # Step 9 from the Step 8 table and manifest
python run_pipeline.py --start-from 8 --stop-after 9   # rebuild LD clumps and the panel
```

Each script can also be run standalone with its own CLI flags, e.g.:

```bash
python -m pipeline.filter_gwas_catalog --output results/01_filtered_gwas_snps.tsv \
  --ledger results/01_gwas_associations.tsv
python -m pipeline.ld_clumping --help
python -m pipeline.final_candidate_panel --help
```

The Step 9 CLI supports `--input`, `--manifest`, `--output`, `--audit` and
`--report` overrides. The runner's `--no-cache` option refreshes the PubMed and
UniProt lookups.

Runtime note: Step 3 streams the full deCODE pQTL summary statistic files
(tens of millions of rows each), which can take several minutes depending on
disk speed and how many protein files are present. Reading the GTEx parquet
files requires `pyarrow` (listed in `requirements.txt`).

### Step outputs and current validation

* **Step 1** records every matching Catalog association in
  `results/01_gwas_associations.tsv`. It ranks single-SNP associations by exact
  decimal p-value and keeps the original fields for tracing each selection.
  Haplotype and SNP–SNP interaction records go to
  `results/01_multi_snp_associations.tsv` for audit. The evidence tables flag
  failed lookups separately from successful searches with no results.
* **Step 8** writes `results/08_domain_ld_clumped_snps_report.txt` with match
  rates, parameters and per-domain counts. The
  `08_domain_ld_clumped_snps.manifest.json` sidecar binds the clumped table to
  the Step 7 snapshot, LD settings, exact founder IDs and reference checksums.
  PLINK provenance files are kept under `results/intermediate/step08_ld/` and
  ignored by Git. LD uses exact rsID matches and the reference panel's GRCh38
  positions; build compatibility of the GWAS records needs independent source
  verification.
* **Step 9** writes `results/09_final_candidate_panel_audit.tsv` and
  `results/09_final_candidate_panel_report.txt`, with all input SNPs, final
  decisions, per-domain counts and the input SHA256.

The current run preserves all 267 Step 7 SNPs. Of these, 237 have unique
reference matches, 18 are absent, 12 have ambiguous duplicate reference IDs and
7 matched variants are unevaluable among the reference founders. Step 8 retains
141 SNPs and marks 89 as within-domain LD-redundant. Step 9 includes the 141
retained SNPs and keeps the 37 unresolved SNPs outside the panel, with all 267
in the audit. See the [Step 8 report](results/08_domain_ld_clumped_snps_report.txt),
[Step 8 validation details](docs/ld_clumping.md#current-real-data-validation)
and [Step 9 report](results/09_final_candidate_panel_report.txt).

### Trait-specific genetic scores and benchmarks

| Step | What it does                                                                                                                       | Main output                                                |
| ---- | ---------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| 10   | [Curate signed GWAS effects](pipeline/gwas_effects.py) for a documented discovery analysis                                          | `verified_effects.tsv`                                   |
| 11   | [Harmonise alleles, check genotype quality and clump LD](pipeline/score_eligibility.py) to select shared variants and samples       | `eligible_variants.tsv` and sample lists                 |
| 12   | [Calculate raw genetic scores](pipeline/paired_scores.py) on the same variants and samples                                          | `individual_scores.tsv`                                  |
| 13   | [Standardise each score against its reference distribution](pipeline/score_standardization.py) and report agreement and sensitivity | `individual_scores.tsv`, `sensitivity.tsv` and figures |

Step 12 compares GWAS effect-size weighting with direction-preserving equal
weighting. Use `--biological-evidence` with the Step 7 and Step 2 tables to add
the exploratory biologically weighted score.

To run Steps 10–13, use a study settings JSON and a fresh run directory. Step 10
reads the GWAS Catalog, the Step 1 association ledger and the Step 7 ranking.
The bundled eligibility settings read the reference panel from `input/` (see
[EUR GRCh38 reference panel](#eur-grch38-reference-panel)).

Run the following from the repository root to calculate skin-colour scores and
benchmark them against PGS001897.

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

Use `python run_pipeline.py --help` for checkpoint and scoring options.
The runner also offers `--pgs001937-output` for ease of skin tanning.
Despite its name, `pipeline.pgs001897_benchmark` is the benchmark tool for every
published score: pass `--score-id` to choose one, and see
`python -m pipeline.pgs001897_benchmark --help` to benchmark an existing
Step 13 checkpoint. Published PGS scoring files default to
`published_PGS/<domain>/<PGS_ID>_hmPOS_GRCh38.txt.gz`. The standalone CLI
accepts a different file through `--score-file`.

The checked-in results cover nine traits in 10 comparisons, because actinic
keratosis is scored in two domains. They report Spearman agreement with
published scores in the shared reference samples. See the
[benchmark summary](results/scores/benchmark_summary.tsv).

For study-specific inputs and commands, see the benchmark guides for
[pigmentation](data/skin_colour_benchmark/README.md),
[inflammation](data/inflammation_benchmark/README.md),
[oxidative stress](data/oxidative_stress_benchmark/README.md) and
[other ageing domains](data/ageing_domain_benchmarks/README.md).

### Thesis figures and benchmark confidence intervals

After a rescore, a standalone script summarises the published-PGS benchmarks
without touching the pipeline outputs:

```bash
python scripts/thesis_figures.py --replace
```

It writes `results/thesis_figures/`: the benchmark summary with 95% confidence
intervals (Fisher z with the Bonett–Wright variance for Spearman's ρ, and a
paired bootstrap for differences between weighting methods), a forest plot of
the agreement and a SNP-selection funnel. See
[benchmark confidence intervals](docs/benchmark_confidence_intervals.md).

### Follow-up analyses

These standalone analyses write their own output folders and do not change
the pipeline outputs.

| Analysis | Command | Output |
| --- | --- | --- |
| Biological-weight sensitivity: reruns Step 12 with evidence increments 0–1.0 | `python scripts/biological_sensitivity.py --replace` | [`results/biological_sensitivity/`](results/biological_sensitivity/) |
| Strongest single SNP and top-k SNPs compared with the full panel | `python scripts/scoring_comparison.py --replace` | [`results/scoring_comparison/`](results/scoring_comparison/) |
| Published score split into the part within ±500 kb of the retained SNPs and the rest | `python scripts/regional_overlap.py --replace` | [`results/regional_overlap/`](results/regional_overlap/) |
| The same split with a ±1 Mb window, as a sensitivity check | `python scripts/regional_overlap.py --window 1000000 --output results/regional_overlap_1mb --replace` | [`results/regional_overlap_1mb/`](results/regional_overlap_1mb/) |
| Domain panels compared with a score from the Haworth et al. (2020) perceived-age leads | `python -m pipeline.perceived_age --help` | [`results/scores/perceived_age/`](results/scores/perceived_age/) |

All except the strongest-SNP comparison need PLINK 2. The regional analysis
needs the local published PGS files and variant audits. The perceived-age
comparison needs the Haworth summary statistics and the UCSC hg38ToHg19 chain
file. None of these inputs is in the repository.

## Tests

Tests use small synthetic fixtures and mock PubMed and UniProt calls. Tests
that invoke PLINK 2 use tiny reference datasets and skip when `plink2` is
unavailable.

```bash
make test
# or:
pytest -v
```

## Continuous Integration

The CI workflow installs dependencies, lints with `ruff` and runs the
fixture-based test suite on pushes to `main` and pull requests targeting `main`.
See [the GitHub Actions workflow](.github/workflows/ci.yml).
It intentionally does not download or process the real databases (the GWAS
Catalog file alone is ~550 MB, and the deCODE pQTL files are several GB each,
some behind a data-access agreement).

## Notes on methodology and reproducibility

* **Domain gene/keyword lists** are registered in `BIOLOGICAL_DOMAINS`.
  `DEFAULT_DOMAIN_NAMES` includes all eight peer domains: genomic stability,
  mitochondrial function, cellular senescence, inflammation, oxidative
  stress/redox homeostasis, barrier and epidermal maintenance, extracellular
  matrix/structural ageing, and pigmentation/photobiology. Oxidative stress is
  not the default or umbrella domain, and pigmentation is a tissue-level
  manifestation rather than the definition of longevity. Step 1 requires
  both a domain gene and a domain trait keyword.
  Select a subset with, for example,
  `python run_pipeline.py --domains cellular_senescence inflammation`.
  Overlapping SNPs are merged into one row: `DOMAIN_TAGS` records every match,
  `PRIMARY_DOMAIN` comes from the lowest-p-value retained association, and the
  two columns are preserved in the final ranked output. Domain lists and all
  **scoring thresholds** are defined in `pipeline/config.py` and are
  meant to be inspected/adjusted — they implement the *heuristic* described in
  the thesis, not a fixed ground truth.
* **Duplicate SNPs are resolved in Step 1**, before any downstream scoring:
  if the same rsID is retained from more than one GWAS Catalog entry, only
  the association with the lowest reported p-value is kept
  (`pipeline.filter_gwas_catalog.deduplicate_by_min_pvalue`), so every later
  step operates on exactly one row per unique SNP.
* **eQTL/pQTL evidence (Step 3, `pipeline/eQTL_pQTL.py`)** summarises
  multiple QTL matches per SNP (e.g. across GTEx tissues or deCODE protein
  files) by the *minimum* p-value and the *number of hits*; the minimum
  p-value drives the tiered score. eQTLs come from GTEx's significant
  variant–gene pairs, matched on GRCh38 position and alleles, and the target
  genes are reported in `EQTL_GENES`. Because deCODE files contain every
  variant, pQTL support requires genome-wide significance (p < 5e-8); weaker
  matches are reported but score 0.
* **PubMed hit counts change over time** as new literature is published, so
  re-running Step 4 on a different date will not reproduce the exact counts
  reported in the thesis supplement — the category thresholds (0 / 1–10 /
  11–100 / >100 hits) are what matters for scoring.
* **Literature evidence (Step 4) and pathway evidence (Step 5) are
  gene-level, not SNP-specific.** Both PubMed searches and Reactome pathway
  lookups target a gene symbol, not an rsID; a SNP that maps to more than one
  gene is assigned the *maximum* gene-level score across its mapped genes
  (see `pipeline.snp_priority_score`).
* **Pathway evidence uses human Reactome pathway IDs.** Step 5 writes one
  row per gene and domain. Step 6 takes the highest score across mapped genes
  in the SNP's primary domain. See the [tier rules and pathway mappings](docs/biological_prioritization.md).
* **`MAIN_REASON`** in the Step 6 ranked table is generated
  automatically from the evidence layers with the largest weighted
  contribution; it is a simplified heuristic summary, not a manual
  curation.
* **Corrections.** Steps 1, 3 and 5 were corrected four times between 3 and
  7 December 2026, and the deCODE pQTL files were expanded on 9 December. See
  the [corrections log](docs/corrections.md) for what each change did and its
  effect on the panel.
