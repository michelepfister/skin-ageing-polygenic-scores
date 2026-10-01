#!/usr/bin/env bash
# Build the complete EUR subset of the supplied GRCh38 1000 Genomes reference.
# Provenance and input download choices: output/README.md.
# Requirements: PLINK 2 on PATH and standard macOS shell utilities.
# Usage: bash "European GRCh38 reference panel/prepare_1000G_EUR.sh" [input-directory] [output-directory]
# Relative directories are resolved from this script's directory.
set -euo pipefail
export LC_ALL=C

# Work relative to the script, independent of the caller's current directory.
cd "$(dirname "$0")"
data_dir="${1:-input}"
output_dir="${2:-output}"
out="$output_dir/1000G_EUR_hg38"
keep="$out.keep"
psam="$data_dir/all_hg38.psam"
plink="${PLINK2:-plink2}"

# Check prerequisites before writing any output.
command -v "$plink" >/dev/null || {
    echo "PLINK 2 executable not found: $plink. Install plink2 on PATH or set PLINK2." >&2
    exit 1
}
echo 'Create the EUR output directory for the panel and audit files.'
mkdir -p "$output_dir"

# Record exact executed commands without requiring process substitution.
: > "$out.commands.log"
run() {
    {
    printf 'COMMAND:'
    printf ' %q' "$@"
    printf '\n'
    } | tee -a "$out.commands.log" >&2
    "$@"
}

# Normalize fresh download names without changing file contents. Existing
# canonical files take precedence; alternate downloads are then left intact.
if [[ ! -e "$data_dir/all_hg38.pvar.zst" && -s "$data_dir/all_hg38_rs.pvar.zst" ]]; then
    echo 'Rename the downloaded rsID PVAR to the canonical raw-panel name.'
    run mv "$data_dir/all_hg38_rs.pvar.zst" "$data_dir/all_hg38.pvar.zst"
fi
if [[ ! -e "$psam" && -s "$data_dir/hg38_corrected.psam" ]]; then
    echo 'Rename the downloaded corrected PSAM to the canonical raw-panel name.'
    run mv "$data_dir/hg38_corrected.psam" "$psam"
fi
for input in "$data_dir/all_hg38.pvar.zst" "$psam"; do
    test -s "$input" || { echo "Missing or empty input: $input" >&2; exit 1; }
done
if [[ ! -s "$data_dir/all_hg38.pgen" && ! -s "$data_dir/all_hg38.pgen.zst" ]]; then
    echo "Missing raw PGEN and PGEN archive in $data_dir" >&2
    exit 1
fi
echo 'Record the PLINK version used to build this panel.'
run "$plink" --version

# Select by named columns, cross-check SuperPop against Population, and reject
# duplicate sample IDs. A #IID header avoids accidental FID/IID interpretation.
echo 'Read sample metadata; check population labels and unique IIDs; write the EUR keep list and population counts.'
run awk -v keep="$keep" -v counts="$out.populations.tsv" '
NR == 1 {
    for (i=1; i<=NF; i++) col[$i]=i
    if (!("#IID" in col) || !("SuperPop" in col) || !("Population" in col)) {
        print "Required #IID/SuperPop/Population columns missing" > "/dev/stderr"; exit 1
    }
    print "#IID" > keep
    split("CEU GBR FIN IBS TSI", order, " ")
    for (i=1; i<=5; i++) eur[order[i]]=1
    next
}
NF {
    id=$(col["#IID"]); super=$(col["SuperPop"]); pop=$(col["Population"])
    if (seen[id]++) {print "Duplicate IID: " id > "/dev/stderr"; bad=1}
    if ((super == "EUR") != (pop in eur)) {
        print "Inconsistent ancestry: " id > "/dev/stderr"; bad=1
    }
    total++
    if (super == "EUR" && (pop in eur)) {print id > keep; n[pop]++; selected++}
}
END {
    if (bad || !selected) exit 1
    print "Population\tSamples" > counts
    for (i=1; i<=5; i++) {
        if (!n[order[i]]) exit 1
        print order[i] "\t" n[order[i]] > counts
    }
    print "EUR_TOTAL\t" selected > counts
    print "INPUT_TOTAL\t" total > counts
    print "Selected " selected " EUR samples from " total " samples."
}' "$psam"

# Only PGEN requires decompression. Write to a temporary derived file and
# rename after success, so interruption cannot leave a usable-looking PGEN.
# Reuse an existing decompressed PGEN; preserve the archive when decompressing.
if [[ ! -s "$data_dir/all_hg38.pgen" ]]; then
    echo 'Decompress the original PGEN archive; PVAR remains compressed and is read directly by PLINK.'
    run "$plink" --zst-decompress "$data_dir/all_hg38.pgen.zst" "$data_dir/all_hg38.pgen.preparing"
    echo 'Publish the successfully decompressed, derived PGEN file.'
    run mv -f "$data_dir/all_hg38.pgen.preparing" "$data_dir/all_hg38.pgen"
else
    echo 'Reuse the existing decompressed input/all_hg38.pgen.'
fi

# Read the canonical raw fileset; vzs denotes its compressed PVAR.
# Preserve all variants, sample pedigrees, phase, and allele definitions.
# Retain only required PVAR columns and header metadata: stale all-population
# INFO frequencies and other bulky annotations are not needed for clumping.
# No MAF, SNP-only, biallelic, chromosome, or relatedness filters are applied.
echo 'Extract all EUR individuals into an uncompressed-PVAR PLINK 2 fileset, preserving genotypes and pedigree.'
run "$plink" \
    --pfile "$data_dir/all_hg38" vzs \
    --keep "$keep" \
    --make-pgen pvar-cols=xheader \
    --out "$out"

# Validate every binary genotype record against the output variant/sample files.
echo 'Validate every output PGEN record with PLINK.'
run "$plink" --pfile "$out" --validate --out "$out.validation"

# Independently verify exact sample membership, population labels, and founders.
echo 'Check that output sample IDs exactly match the EUR keep list and count pedigree founders.'
run awk '
NR==FNR {if (FNR>1) {expected[$1]=1; wanted++}; next}
FNR==1 {for(i=1;i<=NF;i++) col[$i]=i; next}
NF {
    id=$(col["#IID"])
    if (!(id in expected) || seen[id]++ || $(col["SuperPop"])!="EUR") bad=1
    n++
    if (!("PAT" in col) || ($(col["PAT"])=="0" && $(col["MAT"])=="0")) founders++
}
END {
    if (bad || n!=wanted) {print "Output sample validation failed" > "/dev/stderr"; exit 1}
    print "European individuals: " n
    print "Pedigree founders: " founders
}' "$keep" "$out.psam" > "$out.sample_validation.txt"

# Count PVAR data rows independently of PLINK logs and summarize variant types.
echo 'Count output variants and audit missing IDs, non-rsIDs, and multiallelic records.'
run awk '
!/^#/ && NF {
    n++; if ($3==".") missing++; else if ($3!~/^rs[0-9]+$/) nonrs++
    if (index($5,",")) multi++
}
END {
    if (!n) exit 1
    printf "Variants: %.0f\nMissing variant IDs: %.0f\nOther non-rsIDs: %.0f\nMultiallelic records: %.0f\n",n,missing,nonrs,multi
}' "$out.pvar" > "$out.variant_validation.txt"

# Keep a compact report alongside the full commands and PLINK logs.
echo 'Save the final validation report.'
{
    "$plink" --version
    cat "$out.sample_validation.txt" "$out.variant_validation.txt" "$out.populations.tsv"
    echo 'PGEN validation: passed (see .validation.log)'
    echo 'Raw file contents preserved; PVAR and PSAM use canonical all_hg38 names.'
    echo 'All input variants retained; INFO annotations omitted; phase and pedigree retained.'
    echo 'Related individuals are retained. Founders are not guaranteed mutually unrelated.'
    echo 'Step 08 matches rsIDs and uses reference GRCh38 positions for unphased genotype-correlation r-squared.'
    echo 'Step 08 does not use PLINK --clump or require invented effect alleles.'
    echo 'Association build/allele compatibility must be assessed separately when metadata is available.'
    echo 'Commands: see .commands.log and prepare_1000G_EUR.sh.'
} > "$out.report.txt"
cat "$out.report.txt"
