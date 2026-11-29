# European GRCh38 reference panel

Step 8 reads the common prefix `European GRCh38 reference panel/output/1000G_EUR_hg38`:

```text
1000G_EUR_hg38.pgen
1000G_EUR_hg38.pvar
1000G_EUR_hg38.psam
```

These large genotype files are ignored by Git. They must be present locally
or the `GWAS_PIPELINE_LD_REFERENCE_PREFIX` environment variable must identify
another prepared prefix. The current local output paths use relative symlinks
to the prepared genotype files in the sibling `input/` directory. Step 8 hashes
the resolved files and records their paths in its manifest.

## Provenance and precise dataset naming

The existing preparation script and audit metadata identify the raw inputs as
`all_hg38.pgen.zst`, `all_hg38_rs.pvar.zst` and `hg38_corrected.psam`, filenames
listed on the [PLINK reference download page](https://www.cog-genomics.org/plink/2.0/resources).
The prepared PVAR declares a GRCh38 reference FASTA and chromosome lengths
(chr1 248,956,422 bp; chr2 242,193,529 bp) consistent with GRCh38.

The input audit counts 3,202 people, of whom 633 were selected as EUR. This
is consistent with the high-coverage expansion of the 1000 Genomes Phase 3
sample collection. IGSR describes 30× sequencing of the original 2,504
individuals plus 698 related samples, aligned to GRCh38. It is therefore
misleading to call the supplied files the original 2,504-person Phase 3 panel.
See [IGSR high-coverage collection](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
and [Byrska-Bishop et al. (2022)](https://doi.org/10.1016/j.cell.2022.08.004).

No original download timestamp, URL manifest or upstream checksum record was
available for this prepared panel. Its exact historical download version has
not been independently authenticated. The filenames, header and counts support
the provenance description above; they do not prove byte identity with a
particular current download. `SHA256SUMS` fingerprints the local prepared files
for future reproducibility and is not a substitute for upstream checksums.

## Reproduce the preparation

Install a PLINK 2 build supporting `.pgen` input and `--r2-unphased`; verify it
with `plink2 --version`. The existing preparation was recorded with
`PLINK v2.0.0-a.7.10 M1 (29 Sep 2026)`.

From the [PLINK reference resources](https://www.cog-genomics.org/plink/2.0/resources),
select the GRCh38 high-coverage callset, all chromosomes, rsID PVAR and corrected
pedigree PSAM. Place these original downloads in `European GRCh38 reference panel/input/`:

| Input | Purpose |
|---|---|
| `all_hg38.pgen.zst` | Compressed binary genotypes |
| `all_hg38_rs.pvar.zst` | GRCh38 variant records with rsIDs |
| `hg38_corrected.psam` | Samples, corrected pedigrees and population labels |

Retain the download URLs, retrieval date and original checksums when obtaining
a new copy. The resources page distinguishes callsets; choose filenames and
options deliberately rather than substituting an older release. Reproducing
the extraction method from newly obtained inputs does not establish exact
identity with an unversioned historical download.

Run from the repository root:

```bash
bash "European GRCh38 reference panel/prepare_1000G_EUR.sh"
```

The script resolves paths relative to its own directory and accepts optional
input/output directories as its first/second arguments. It uses `PLINK2` when set
and otherwise `plink2`. It overwrites derived output on rerun. Canonical raw
names `all_hg38.pvar.zst` and `all_hg38.psam` are accepted; fresh download names
are renamed to those names without changing their contents. PGEN is decompressed
only if no decompressed copy exists; its download archive is preserved. PVAR
remains compressed on input and is read via `--pfile input/all_hg38 vzs`.

The script selects `SuperPop == EUR` and cross-checks the populations CEU, GBR,
FIN, IBS and TSI. It checks unique sample IDs, validates the resulting PGEN with
PLINK, reconciles the keep list with the output PSAM and writes variant/sample
counts. It keeps all input variants and pedigree information, without MAF,
biallelic-only, chromosome or relatedness filtering. It omits bulky INFO
annotations, including all-population frequencies, from the output PVAR.

After preparation, fingerprint the exact derived files:

```bash
cd "European GRCh38 reference panel/output"
shasum -a 256 1000G_EUR_hg38.pgen 1000G_EUR_hg38.pvar 1000G_EUR_hg38.psam > SHA256SUMS
shasum -a 256 -c SHA256SUMS
```

## Observed panel contents and LD interpretation

| Population | Individuals |
|---|---:|
| CEU | 179 |
| GBR | 91 |
| FIN | 99 |
| IBS | 157 |
| TSI | 107 |
| **Total EUR** | **633** |

There are 525 pedigree founders. Related individuals remain in the files;
PLINK's default LD computation uses founders, who are not guaranteed mutually
unrelated. This sample composition should be considered when interpreting EUR
LD and when choosing a reference for a final panel.

The prepared files contain 75,193,455 variant records, including 264,374
multiallelic records, 1,161,074 records with missing IDs and 132,788 other
non-rsID records. Some sites may be monomorphic in EUR. These are counts for
the whole reference, not Step 7 candidate counts.

Step 8 matches candidate rsIDs and uses reference positions. It requests
unphased genotype-correlation r² using `--r2-unphased`, with major/nonmajor
allele columns to record multiallelic interpretation. It does not use
PLINK `--clump`, does not fabricate pseudo-p-values, and does not need an
invented GWAS effect-allele column. Effect-allele harmonization remains a
separate requirement if a later analysis uses signed effects or PRS weights.
The Step 7 snapshot lacks coordinates and declared build; matching by rsID
does not independently establish its build compatibility.

## Small audit files kept in Git

- `1000G_EUR_hg38.keep`: exact selected sample IDs.
- `1000G_EUR_hg38.populations.tsv`: population counts and original input total.
- `1000G_EUR_hg38.sample_validation.txt`: sample and founder counts.
- `1000G_EUR_hg38.variant_validation.txt`: variant/ID/multiallelic counts.
- `1000G_EUR_hg38.report.txt`: portable snapshot of the existing preparation audit.
- `SHA256SUMS`: checksums of the local prepared genotype files.

The existing audit recorded successful full PGEN validation. Historical logs
containing machine-specific absolute paths and hostnames were not copied into
this repository; they are not needed to run Step 8. Running the preparation
script creates fresh command and PLINK logs beside the reference. Those
runtime logs and genotype files are ignored by Git, while this README, the
script and small audit metadata remain trackable.

See [Step 8 methodology](../../../docs/ld_clumping.md) for LD parameters,
domain-specific selection and output/QC definitions.
