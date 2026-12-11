# Skin Ageing Polygenic Scores

An integrative pipeline for prioritizing variants across eight biological
domains related to skin aging and longevity. The default run builds a candidate
panel in Steps 1–9. Optional Steps 10–13 build and compare trait-specific genetic
scores.

## Pipeline steps

| # | Methods section                          | Script                                                                    | Output                                           |
| - | ---------------------------------------- | ------------------------------------------------------------------------- | ------------------------------------------------ |
| 1 | 2.1 Filter GWAS Catalog                  | [`pipeline/filter_gwas_catalog.py`](pipeline/filter_gwas_catalog.py)     | `results/01_filtered_gwas_snps.tsv`            |
| 2 | 2.2 Skin expression evidence             | [`pipeline/skin_expression.py`](pipeline/skin_expression.py)             | `results/02_skin_expression_scores.tsv`        |
| 3 | 2.3 GTEx eQTL / deCODE pQTL evidence     | [`pipeline/eQTL_pQTL.py`](pipeline/eQTL_pQTL.py)                         | `results/03_eqtl_pqtl_evidence.tsv`            |
| 4 | 2.4a Literature evidence (PubMed)        | [`pipeline/literature_evidence.py`](pipeline/literature_evidence.py)     | `results/04_literature_evidence.tsv`           |
| 5 | 2.4b Pathway evidence (Reactome)         | [`pipeline/pathway_evidence.py`](pipeline/pathway_evidence.py)           | `results/05_pathway_evidence.tsv`              |
| 6 | 2.5 SNP priority score                   | [`pipeline/snp_priority_score.py`](pipeline/snp_priority_score.py)       | `results/06_snp_priority_score.tsv`            |
| 7 | Within-domain normalization and ranking  | [`pipeline/domain_ranking.py`](pipeline/domain_ranking.py)               | `results/07_domain_normalized_ranked_snps.tsv` |
| 8 | Biology-aware LD clumping within domains | [`pipeline/ld_clumping.py`](pipeline/ld_clumping.py)                     | `results/08_domain_ld_clumped_snps.tsv`        |
| 9 | Final candidate-panel assembly and QC    | [`pipeline/final_candidate_panel.py`](pipeline/final_candidate_panel.py) | `results/09_final_candidate_panel.tsv`         |

Steps 6 and 7 retain every SNP and preserve the SNP evidence columns. Step 6
computes `SNP_PRIORITY_SCORE`; Step 7 retains it and adds `DOMAIN_RANK`,
`DOMAIN_PERCENTILE` and `DOMAIN_SIZE`, grouped by existing `PRIMARY_DOMAIN` values.
Tied scores share competition ranks; best scores and singleton domains receive
percentile 1.0. Missing scores rank last. Outputs use deterministic SNP ordering.
See [methodology and output contract](docs/biological_prioritization.md) for the
formula, missing-score rules, normalization comparison and scientific limitations.
Step 8 annotates every Step 7 row as `retained`, `clumped`,
`missing_reference`, `ambiguous_reference` or `unevaluable_reference`.
Monomorphic/no-call variants among founders remain unresolved. Duplicate reference IDs remain
unresolved and are excluded from LD calculation, with their records preserved
in the command manifest. It uses PLINK 2 genotype-correlation r² and greedy Python
selection independently within each `PRIMARY_DOMAIN`, keeping the better
biologically ranked SNP when variants are redundant. Biological scores are
never converted to GWAS p-values. Defaults are r² ≥ 0.20 within 500 kb
(both boundaries included), configurable in `pipeline/config.py`.
See [Step 8 methodology, output columns and QC](docs/ld_clumping.md).
Step 9 includes only Step 8 LD-retained SNPs in the high-confidence candidate panel,
excludes clumped SNPs as redundant and documents missing/ambiguous/unevaluable SNPs
as unresolved in a full audit. Every input SNP and its original evidence/ranks remain
traceable. New `FINAL_DOMAIN_RANK` and `FINAL_DOMAIN_SIZE` describe included SNPs
after LD filtering. No additional biological cutoff or per-domain quota is applied.
See [Step 9 policy, validation and outputs](docs/final_candidate_panel.md).
This candidate panel supports downstream PRS development; it is not a finished PRS.
`SNP_PRIORITY_SCORE` is not a PRS effect-size weight.

Trait-specific scoring starts from the full Step 7 ranked SNP table. It
verifies phenotype-specific effects and applies its own eligibility checks and
LD clumping for each trait. See the [scoring and benchmark workflow](#trait-specific-genetic-scores-and-benchmarks).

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

Step 8 and the scoring workflow use the EUR GRCh38 reference. Prepare these
local files separately from the Git checkout:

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
# Optional reference location override, without the file extension:
export GWAS_PIPELINE_LD_REFERENCE_PREFIX=/path/to/1000G_EUR_hg38
```

## Running the pipeline

Run Steps 1–9 to build the candidate panel:

```bash
python run_pipeline.py
```

With no `--domains` argument, Step 1 evaluates all eight configured longevity
domains. A targeted run can select one or more domains explicitly:

```bash
python run_pipeline.py --domains genomic_stability cellular_senescence
python run_pipeline.py --domains oxidative_stress
```

Run Steps 6–7 from the existing evidence snapshots without network access:

```bash
python run_pipeline.py --start-from 6 --stop-after 7
```

Run Step 8 alone from the existing Step 7 snapshot (no network access):

```bash
python run_pipeline.py --start-from 8 --stop-after 8
python -m pipeline.ld_clumping --help
```

Run Step 9 directly from the checked-in Step 8 table and its matching manifest.

```bash
python run_pipeline.py --start-from 9 --stop-after 9
python -m pipeline.final_candidate_panel --help
```

To rebuild both the LD clumps and the candidate panel from Step 7, run
`python run_pipeline.py --start-from 8 --stop-after 9`.

Step 9 also writes `results/09_final_candidate_panel_audit.tsv` and
`results/09_final_candidate_panel_report.txt`, with all input SNPs, final decisions,
per-domain counts and the input SHA256. Defaults are configured in `pipeline/config.py`;
the standalone CLI supports `--input`, `--manifest`, `--output`, `--audit` and
`--report` overrides.
The current snapshot yields 141 included SNPs, 89 LD exclusions and 37 unresolved
SNPs, with all 267 SNPs preserved in the audit.

Step 8 writes
`results/08_domain_ld_clumped_snps_report.txt` with match rates, parameters and
per-domain counts. The `08_domain_ld_clumped_snps.manifest.json` sidecar binds the
clumped table to the Step 7 snapshot, LD settings, exact founder IDs and
reference checksums. PLINK provenance artifacts are kept together
under `results/intermediate/step08_ld/` and ignored by Git. Missing-reference
SNPs remain explicitly unevaluated and Step 9 keeps them unresolved outside the
high-confidence panel. LD uses exact rsID matches and the reference panel's
GRCh38 positions. Build compatibility for the GWAS records requires independent
source verification.

Run (or re-run) a subset of steps, e.g. only Step 3:

```bash
python run_pipeline.py --start-from 3 --stop-after 3
```

Each script can also be run standalone with its own CLI flags, e.g.:

```bash
python -m pipeline.filter_gwas_catalog --output results/01_filtered_gwas_snps.tsv \
  --ledger results/01_gwas_associations.tsv
```

Step 1 records every matching Catalog association in the ledger. It ranks
single-SNP associations by exact decimal p-value and keeps the original fields
for tracing each selection. It writes haplotype and SNP–SNP interaction records
to `results/01_multi_snp_associations.tsv` for audit. The runner's `--no-cache`
option refreshes the PubMed and UniProt lookups. The evidence tables flag
failed lookups separately from successful searches with no results.

Runtime note: Step 3 streams the full deCODE pQTL summary statistic files
(tens of millions of rows each), which can take several minutes depending on
disk speed and how many protein files are present. Reading the GTEx parquet
files requires `pyarrow` (listed in `requirements.txt`).

### Current Step 8 validation

The completed run preserves all 267 Step 7 SNPs. Of these, 237 have unique
reference matches, 18 are absent, 12 have ambiguous duplicate reference IDs and
7 matched variants are unevaluable among the reference founders. Ambiguous and
unevaluable variants remain explicitly unresolved and do not enter LD selection.
The run retained 141 SNPs and marked 89 as within-domain LD-redundant. See the
[Step 8 report](results/08_domain_ld_clumped_snps_report.txt) and
[validation details](docs/ld_clumping.md#current-real-data-validation).

### Trait-specific genetic scores and benchmarks

| Step | What it does                                                                                                                       | Main output                                                |
| ---- | ---------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| 10   | [Curate signed GWAS effects](pipeline/gwas_effects.py) for a documented discovery analysis                                          | `verified_effects.tsv`                                   |
| 11   | [Harmonize alleles, check genotype quality and clump LD](pipeline/score_eligibility.py) to select shared variants and samples       | `eligible_variants.tsv` and sample lists                 |
| 12   | [Calculate raw genetic scores](pipeline/paired_scores.py) on the same variants and samples                                          | `individual_scores.tsv`                                  |
| 13   | [Standardize each score against its reference distribution](pipeline/score_standardization.py) and report agreement and sensitivity | `individual_scores.tsv`, `sensitivity.tsv` and figures |

Step 12 compares GWAS effect-size weighting with direction-preserving equal
weighting. Use `--biological-evidence` with the Step 7 and Step 2 tables to add
the exploratory biologically weighted score.

To run Steps 10–13, use a study settings JSON and a fresh run directory. Step 10
reads the GWAS Catalog, the Step 1 association ledger and the Step 7 ranking.
The bundled skin-colour eligibility JSON points to
`European GRCh38 reference panel/input/1000G_EUR_hg38`. If you prepared the
reference under `output/`, copy the JSON alongside the original, set
`reference_prefix` to `../../European GRCh38 reference panel/output/1000G_EUR_hg38`,
and use that copy with `--eligibility-config`.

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
The runner also offers `--pgs001937-output` for ease of skin tanning. Use
`python -m pipeline.pgs001897_benchmark --help` to benchmark an existing
Step 13 checkpoint. Published PGS scoring files default to
`published_PGS/<domain>/<PGS_ID>_hmPOS_GRCh38.txt.gz`. The standalone CLI
accepts a different file through `--score-file`.

The checked-in results cover ten traits in 11 comparisons, because actinic
keratosis is scored in two domains. They report Spearman agreement with
published scores in the shared reference samples. See the
[benchmark summary](results/scores/benchmark_summary.tsv).

For study-specific inputs and commands, see the benchmark guides for
[pigmentation](data/skin_colour_benchmark/README.md),
[inflammation](data/inflammation_benchmark/README.md),
[oxidative stress](data/oxidative_stress_benchmark/README.md) and
[other ageing domains](data/ageing_domain_benchmarks/README.md).
The [original scoring design](docs/paired_genetic_scores_plan.md) describes the
methodology and rationale.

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
  matrix/structural aging, and pigmentation/photobiology. Oxidative stress is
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
  the report, not a fixed ground truth.
* **Duplicate SNPs are resolved in Step 2.1**, before any downstream scoring:
  if the same rsID is retained from more than one GWAS Catalog entry, only
  the association with the lowest reported p-value is kept
  (`pipeline.filter_gwas_catalog.deduplicate_by_min_pvalue`), so every later
  step operates on exactly one row per unique SNP.
* **eQTL/pQTL evidence (Step 2.3, `pipeline/eQTL_pQTL.py`)** summarizes
  multiple QTL matches per SNP (e.g. across GTEx tissues or deCODE protein
  files) by the *minimum* p-value and the *number of hits*; the minimum
  p-value drives the tiered score. eQTLs come from GTEx's significant
  variant–gene pairs, matched on GRCh38 position and alleles, and the target
  genes are reported in `EQTL_GENES`. Because deCODE files contain every
  variant, pQTL support requires genome-wide significance (p < 5e-8); weaker
  matches are reported but score 0.
* **PubMed hit counts change over time** as new literature is published, so
  re-running Step 4 on a different date will not reproduce the exact counts
  reported in the paper's supplement — the category thresholds (0 / 1–10 /
  11–100 / >100 hits) are what matters for scoring.
* **Literature evidence (Step 2.4a) and pathway evidence (Step 2.4b) are
  gene-level, not SNP-specific.** Both PubMed searches and Reactome pathway
  lookups target a gene symbol, not an rsID; a SNP that maps to more than one
  gene is assigned the *maximum* gene-level score across its mapped genes
  (see `pipeline.snp_priority_score`).
* **Pathway evidence uses human Reactome pathway IDs.** Step 5 writes one
  row per gene and domain. Step 6 takes the highest score across mapped genes
  in the SNP's primary domain. See the [tier rules and pathway mappings](docs/biological_prioritization.md).
* **`MAIN_REASON`** in the final ranked table (Step 6) is generated
  automatically from the evidence layers with the largest weighted
  contribution; it is a simplified heuristic summary, not a manual
  curation.
