# Skin Aging and Longevity SNP Prioritization Pipeline

An integrative pipeline for prioritizing variants across the major mechanisms
of skin aging and longevity. Oxidative stress and redox homeostasis remain
important, but are evaluated as one biological domain among several rather
than defining the model. The pipeline writes a TSV file after every step.

## Pipeline steps

| # | Methods section                          | Script                                                                    | Output                                           |
|---|------------------------------------------|---------------------------------------------------------------------------|--------------------------------------------------|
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

See the [paired genetic-score implementation plan](docs/paired_genetic_scores_plan.md)
for the pipeline review, prerequisite repairs, phenotype/effect harmonization,
shared SNP/sample selection, and separate reference standardization needed to
compare weighted and direction-preserving equal-weight scores. This is a plan;
the genetic-score stages are not implemented.

All gene lists, keyword lists, scoring thresholds and the SNP priority score weights
are defined in one place: [`pipeline/config.py`](pipeline/config.py).

## Requirements

* Python 3.10+
* [PLINK 2](https://www.cog-genomics.org/plink/2.0/) on `PATH` for Step 8
  (`plink2 --version` must succeed; override its executable using `PLINK2`).
* The prepared EUR GRCh38 reference files described below for Step 8.
* The raw input databases (see below) - **not included in this repository**
  because they are far too large and/or subject to third-party redistribution
  terms.

## Setup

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

Step 8 expects these local reference files (large genotype files are ignored
by Git and must be prepared separately on another machine):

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

Run everything end to end:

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

Run Step 9 alone when you have a Step 8 table and its matching manifest.
For the historical checked-in table, regenerate Steps 8–9 first.

```bash
python run_pipeline.py --start-from 8
python run_pipeline.py --start-from 9 --stop-after 9
python -m pipeline.final_candidate_panel --help
```

Step 9 also writes `results/09_final_candidate_panel_audit.tsv` and
`results/09_final_candidate_panel_report.txt`, with all input SNPs, final decisions,
per-domain counts and the input SHA256. Defaults are configured in `pipeline/config.py`;
the standalone CLI supports `--input`, `--manifest`, `--output`, `--audit` and
`--report` overrides.
The current snapshot yields 141 included SNPs, 89 LD exclusions and 37 unresolved
SNPs, with all 267 SNPs preserved in the audit.

On successful completion, it also writes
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

Step 1 records every matching Catalog association in the ledger before selecting
one per SNP. It ranks exact decimal p-values first and keeps the original fields
for tracing each selection. The runner's `--no-cache` option refreshes the
PubMed and UniProt lookups. The evidence tables flag failed lookups separately
from successful searches with no results.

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

## Tests

Unit tests run against small synthetic fixtures in `tests/fixtures/` (not the
full raw databases), and mock the PubMed/UniProt network calls, so they run
quickly and without internet access. Step 8 tests use tiny reference fixtures
and mocked PLINK execution rather than the full reference panel:

```bash
make test
# or:
pytest -v
```

## Continuous Integration

[`\.github/workflows/ci.yml`](.github/workflows/ci.yml) installs dependencies,
lints with `ruff`, and runs the fixture-based test suite on every push/PR.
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
