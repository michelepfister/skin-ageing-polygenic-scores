"""Compare frozen trait scores with published polygenic scores."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from pipeline.ld_clumping import _run_plink
from pipeline.paired_scores import (
    FREQUENCY_FIELDS,
    SAMPLE_FILES,
    _check_plink,
    _index,
    _prepare_genotypes,
    _publish,
    _read_checkpoint,
    _read_plink_samples,
    _sample_id,
    _write_manifest,
)
from pipeline.score_eligibility import (
    AUTOSOMES,
    BASES,
    COMPLEMENT,
    Locus,
    _chrom,
    _harmonise,
    _read_tsv,
    _scan_pvar,
    _sha,
    _snapshot,
    _tsv,
)
from pipeline.score_standardization import _sealed_file
from pipeline.utils import sha256_file

REPO_ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Benchmark:
    phenotype: str
    initial_sample_size: str
    study_direction: str
    published_direction: str
    direction_label: str
    primary_domain: str = "pigmentation"
    weight_type: str = "beta"
    position_batches: bool = False
    additional_domains: tuple[str, ...] = ()
    reverse_published_direction: bool = False

    @property
    def domains(self):
        return (self.primary_domain, *self.additional_domains)


BENCHMARKS = {
    "PGS001897": Benchmark(
        "Skin color", "4,985 Iberian ancestry individuals", "lighter skin", "darker skin", "darker",
    ),
    "PGS001937": Benchmark(
        "Ease of skin tanning", "4,973 Iberian ancestry individuals", "tans more readily",
        "tans less readily", "less_tanning",
    ),
    "PGS004336": Benchmark(
        "Gamma glutamyltransferase", "", "higher ggt", "higher ggt", "higher_ggt",
        primary_domain="oxidative_stress",
    ),
    "PGS000260": Benchmark(
        "LOX-1 protein levels", "", "higher lox-1", "higher lox-1", "higher_lox1",
        primary_domain="oxidative_stress", weight_type="NR",
    ),
    "PGS000017": Benchmark(
        "Inflammatory bowel disease", "", "higher ibd risk", "higher ibd risk", "higher_ibd_risk",
        primary_domain="inflammation", weight_type="NR", position_batches=True,
    ),
    "PGS004335": Benchmark(
        "C-reactive protein", "", "higher crp", "higher crp", "higher_crp",
        primary_domain="inflammation",
    ),
    "PGS000252": Benchmark(
        "IL-6 protein levels", "", "higher il-6", "higher il-6", "higher_il6",
        primary_domain="inflammation", weight_type="NR",
    ),
    "PGS020001": Benchmark(
        "Actinic keratosis", "", "higher actinic keratosis susceptibility",
        "higher actinic keratosis susceptibility", "higher_actinic_keratosis_susceptibility",
        primary_domain="genomic_stability", additional_domains=("extracellular_matrix",),
        position_batches=True,
    ),
    "PGS004721": Benchmark(
        "Aspartate aminotransferase", "", "higher ast", "higher ast", "higher_ast",
        primary_domain="mitochondrial_function", position_batches=True,
    ),
    "PGS002143": Benchmark(
        "Hand grip strength (mean of both)", "", "stronger grip", "stronger grip", "weaker_grip",
        primary_domain="mitochondrial_function", position_batches=True, reverse_published_direction=True,
    ),
}

SOURCE_FIELDS = ("rsID", "hm_rsID", "hm_chr", "hm_pos", "effect_allele", "other_allele", "effect_weight")
AUDIT_FIELDS = ("source_row", *SOURCE_FIELDS, "reference_id", "variant_key", "counted_allele",
                "allele_alignment", "reason")
METHODS = ("weighted", "equal")
AGREEMENT_FIELDS = ("method", "spearman_rho", "sample_count", "status")
SUMMARY_FIELDS = ("trait", "primary_domain", "published_pgs", *AGREEMENT_FIELDS, "retained_snps",
                  "published_variants", "used_published_variants", "detail", "benchmark_path")


def _read_published(data, score_id):
    benchmark = BENCHMARKS[score_id]
    with gzip.open(io.BytesIO(data), mode="rt", encoding="utf-8", newline="") as handle:
        meta = {}
        for line in handle:
            if not line.startswith("#"):
                break
            if "=" in line and not line.startswith("##"):
                key, value = line[1:].rstrip().split("=", 1)
                meta[key] = value
        else:
            raise ValueError(f"{score_id} file has no variant table")
        columns = line.rstrip().split("\t")
        required = set(SOURCE_FIELDS)
        inferred_other = benchmark.primary_domain != "pigmentation" and "other_allele" not in columns
        if benchmark.position_batches:
            required.discard("rsID")
        if inferred_other:
            required.remove("other_allele")
            required.update(("hm_inferOtherAllele", "hm_source"))
        if (not required <= set(columns) or len(set(columns)) != len(columns)
                or any(col.startswith(("dosage_", "is_dominant", "is_recessive")) for col in columns)):
            raise ValueError(f"Expected additive {score_id} scoring columns")
        count = 0
        for i, values in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if len(values) != len(columns):
                raise ValueError(f"Malformed {score_id} variant row {i}")
            count = i
            row = dict(zip(columns, values))
            if inferred_other:
                row["other_allele"] = row["hm_inferOtherAllele"] if row["hm_source"] == "ENSEMBL" else ""
            yield {key: row.get(key, "") for key in SOURCE_FIELDS} | {"source_row": i}
    if (meta.get("pgs_id"), meta.get("HmPOS_build"), meta.get("weight_type")) != (
        score_id, "GRCh38", benchmark.weight_type
    ) or meta.get("variants_number") != str(count):
        raise ValueError(f"Expected a GRCh38 {score_id} file with the declared number of additive weights")


def _published_target(row):
    chrom, pos = _chrom(row["hm_chr"]), row["hm_pos"]
    ea, oa = row["effect_allele"].upper(), row["other_allele"].upper()
    if not chrom or not pos.isascii() or not pos.isdecimal() or int(pos) <= 0:
        return None, "missing_harmonised_position"
    if chrom not in AUTOSOMES:
        return None, "non_autosomal"
    if ea == oa or not ea or not oa or not set(ea + oa) <= BASES:
        return None, "unsupported_source_alleles"
    if len(ea) == len(oa) == 1 and ea.translate(COMPLEMENT) == oa:
        return None, "unresolved_palindromic_strand"
    try:
        valid_weight = math.isfinite(float(row["effect_weight"]))
    except ValueError:
        valid_weight = False
    if not valid_weight:
        return None, "invalid_weight"
    return (chrom, int(pos), ea, oa), ""


def _match_variants(source_rows, pvar):
    audit, targets, ids = [], {}, set()
    for row in source_rows:
        audit.append(row)
        target, reason = _published_target(row)
        if reason:
            row["reason"] = reason
            continue
        aliases = {row[key] for key in ("hm_rsID", "rsID") if row[key].startswith("rs")}
        if not aliases:
            row["reason"] = "missing_variant_id"
            continue
        ids.update(aliases)
        targets[row["source_row"]] = (*target, sorted(aliases))

    records, identities, digest, _ = _scan_pvar(
        pvar, ids, {target[:2] for target in targets.values()}, "GRCh38",
    )
    matches = {}
    for row in audit:
        target = targets.get(row["source_row"])
        if target is None:
            continue
        *alleles, aliases = target
        chrom, pos, ea, oa = alleles
        successful = []
        reasons = []
        for snp in aliases:
            loci = records.get(snp, [])
            if len(ea) == len(oa) == 1:
                locus, counted, alignment, reason = _harmonise(alleles, loci, identities, None)
            elif (len(loci) == 1 and (loci[0].chromosome, loci[0].position) == (chrom, pos)
                  and {loci[0].ref, loci[0].alt} == {ea, oa}
                  and identities[chrom, pos, frozenset((ea, oa))] == 1):
                locus, counted, alignment, reason = loci[0], ea, "exact_sequence", ""
            else:
                locus, counted, alignment, reason = None, "", "", "unresolved_sequence_variant"
            if locus:
                successful.append((snp, locus, counted, alignment))
            elif loci:
                reasons.append(reason)
        if len(successful) == 1:
            snp, locus, counted, alignment = successful[0]
            row.update(reference_id=snp, variant_key=locus.key("GRCh38"), counted_allele=counted,
                       allele_alignment=alignment, reason="matched")
            matches[row["source_row"]] = locus
        else:
            row["reason"] = ("ambiguous_reference_match" if successful else
                             "|".join(sorted(set(reasons))) or "missing_reference_variant")
    frequencies = Counter(row["reference_id"] for row in audit if row["reason"] == "matched")
    pool = {}
    for row in audit:
        if row["reason"] == "matched":
            snp = row["reference_id"]
            if frequencies[snp] > 1:
                row["reason"] = "duplicate_published_target"
            else:
                pool[snp] = matches[row["source_row"]]
    return audit, pool, digest


def _prepare_position_batches(work, source_rows, pvar, expected_digest):
    """Partition the published rows and reference so peak memory stays below a genome-wide join."""
    batches = [str(i) for i in range(1, 23)]
    with ExitStack() as stack:
        writers = {
            chrom: csv.DictWriter(
                stack.enter_context((work / f"published-{chrom}.tsv").open("w", newline="")),
                ("source_row", *SOURCE_FIELDS), delimiter="\t",
            )
            for chrom in (*batches, "unmapped")
        }
        for writer in writers.values():
            writer.writeheader()
        for row in source_rows:
            chrom = _chrom(row["hm_chr"])
            writers[chrom if chrom in writers else "unmapped"].writerow(row)
    digest = hashlib.sha256()
    with ExitStack() as stack:
        outputs = {
            chrom.encode(): stack.enter_context((work / f"reference-{chrom}.tsv").open("wb"))
            for chrom in batches
        }
        reference = stack.enter_context(pvar.open("rb"))
        for line in reference:
            digest.update(line)
            if line.startswith(b"##"):
                continue
            if line.split()[:5] != [b"#CHROM", b"POS", b"ID", b"REF", b"ALT"]:
                raise ValueError(f"{pvar}: expected PVAR #CHROM POS ID REF ALT columns")
            break
        for line in reference:
            digest.update(line)
            chrom = line.split(None, 1)[0].upper().removeprefix(b"CHR")
            if chrom in outputs:
                outputs[chrom].write(line)
    if digest.hexdigest() != expected_digest:
        raise ValueError(f"{pvar}: reference fingerprint differs from the Step 11 manifest")
    return (*batches, "unmapped")


def _match_position_batch(audit, reference, chrom):
    """Match one chromosome by unique position and allele pair."""
    positions = set()
    for row in audit:
        _, reason = _published_target(row)
        if reason:
            row["reason"] = reason
        else:
            positions.add(row["hm_pos"].encode())
    if not positions:
        return {}

    by_position = defaultdict(list)
    with reference.open("rb") as handle:
        for line in handle:
            _, pos, identifier, ref, alt, *_ = line.split(None, 5)
            if pos in positions:
                by_position[int(pos)].append((identifier, ref.decode().upper(), alt.decode().upper()))
    ids = {identifier for records in by_position.values() for identifier, _, _ in records}
    id_counts = Counter()
    with reference.open("rb") as handle:
        for line in handle:
            identifier = line.split(None, 3)[2]
            if identifier in ids:
                id_counts[identifier] += 1

    matches = {}
    for row in audit:
        if "reason" in row:
            continue
        pos = int(row["hm_pos"])
        ea, oa = row["effect_allele"].upper(), row["other_allele"].upper()
        records = by_position.get(pos, ())
        successful = []
        for identifier, ref, alt in records:
            if {ea, oa} == {ref, alt}:
                successful.append((identifier, ref, alt, ea, "position_allele_pair"))
            elif (len(ea) == len(oa) == 1
                  and {ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)} == {ref, alt}):
                successful.append((
                    identifier, ref, alt, ea.translate(COMPLEMENT), "position_strand_complement",
                ))
        if len(successful) != 1:
            row["reason"] = ("ambiguous_reference_match" if successful else
                             "reference_allele_mismatch" if records else "missing_reference_variant")
            continue
        identifier, ref, alt, counted, alignment = successful[0]
        aliases = {row[name].encode() for name in ("hm_rsID", "rsID") if row[name].startswith("rs")}
        if aliases and identifier not in aliases:
            row["reason"] = "reference_id_mismatch"
        elif identifier == b"." or id_counts[identifier] != 1:
            row["reason"] = "duplicate_or_missing_reference_id"
        else:
            snp = identifier.decode()
            locus = Locus(chrom, pos, ref, alt)
            row.update(reference_id=snp, variant_key=locus.key("GRCh38"), counted_allele=counted,
                       allele_alignment=alignment, reason="matched")
            matches[snp] = locus
    counts = Counter(row["reference_id"] for row in audit if row["reason"] == "matched")
    for row in audit:
        if row["reason"] == "matched" and counts[row["reference_id"]] > 1:
            row["reason"] = "duplicate_published_target"
            matches.pop(row["reference_id"], None)
    return matches


def _study_scores(standardized, manifest, upstream, selected, benchmark):
    name = "individual_scores.tsv"
    extra = ("biological_z",) if manifest.get("biological") else ()
    rows = _read_tsv(_sealed_file(standardized, manifest, name), standardized / name, (
        "analysis_id", "phenotype", "primary_domain", "weighted_z", "equal_z", "FID", "IID", *extra,
    ))
    models = {}
    for analysis_id, analysis in upstream["analyses"].items():
        settings = analysis["settings"]
        match = settings.get("catalog_match", {})
        if settings.get("phenotype") != benchmark.phenotype:
            continue
        if benchmark.initial_sample_size and (
            match.get("PUBMEDID"), match.get("DISEASE/TRAIT"), match.get("INITIAL SAMPLE SIZE")
        ) != ("36672889", benchmark.phenotype, benchmark.initial_sample_size):
            continue
        models[analysis_id] = settings
    if len(models) != 1:
        raise ValueError(
            f"Benchmark requires one reviewed {benchmark.phenotype} analysis"
        )
    analysis_id, settings = next(iter(models.items()))
    if settings["higher_phenotype_means"].strip().lower() != benchmark.study_direction:
        raise ValueError(f"Benchmark direction differs from the checkpoint for {benchmark.phenotype}")
    name = "sensitivity.tsv"
    comparisons = _read_tsv(_sealed_file(standardized, manifest, name), standardized / name, (
        "analysis_id", "phenotype", "primary_domain", "retained", "standardization_status",
    ))
    model_info = _index(
        (row for row in comparisons if row["analysis_id"] == analysis_id
         and row["phenotype"] == benchmark.phenotype),
        lambda row: row["primary_domain"], f"Step 13 {benchmark.phenotype} models",
    )
    by_domain = {}
    for domain in benchmark.domains:
        study = _index((row for row in rows if row["analysis_id"] == analysis_id
                        and row["primary_domain"] == domain and row["phenotype"] == benchmark.phenotype),
                       _sample_id, f"Step 13 {benchmark.phenotype} scores in {domain}")
        model = model_info.get(domain)
        if model is None:
            raise ValueError(f"Step 13 did not audit {benchmark.phenotype} in {domain}")
        status = model["standardization_status"]
        retained = int(model["retained"])
        if status == "skipped_empty":
            if study or retained != 0:
                raise ValueError(f"Empty model has scores or retained variants in {domain}")
        elif study.keys() != selected or not selected:
            raise ValueError(
                f"Step 13 {benchmark.phenotype} scores do not cover the frozen samples in {domain}"
            )
        if status == "standardized" and any(
            not math.isfinite(float(row[f"{method}_z"])) for row in study.values() for method in METHODS
        ):
            raise ValueError("Study scores must be finite")
        by_domain[domain] = (study if status == "standardized" else {}, retained, status)
    return by_domain


def _agreement_row(method, study, published):
    if any(value in (None, "") for value in study):
        return {"method": method, "spearman_rho": None, "sample_count": len(study),
                "status": "unavailable"}
    ranks = pd.DataFrame({"study": [float(value) for value in study], "published": published}).rank()
    a, b = ranks["study"], ranks["published"]
    rho = float(a.corr(b)) if a.nunique() > 1 and b.nunique() > 1 else None
    return {"method": method, "spearman_rho": rho, "sample_count": len(study),
            "status": "defined" if rho is not None else "constant_score"}


def _calculate(stage, plink, files, pool, audit, selected, reference, commands, score_id, *, chromosome=None):
    _prepare_genotypes(stage, plink, files, pool, selected, "GRCh38", commands, chromosome=chromosome)
    keep = "reference_samples.keep"
    _tsv(stage / keep, ("#FID", "IID"), ({"#FID": f, "IID": i} for f, i in sorted(reference)))
    command = [plink, "--pfile", "subset", "--keep", keep, "--nonfounders", "--freq",
               "cols=chrom,ref,alt,altfreq,nobs", "--out", "reference"]
    commands.append(command)
    _run_plink(command, cwd=stage)
    freq_file = stage / "reference.afreq"
    freq = _index(_read_tsv(freq_file.read_bytes(), freq_file, FREQUENCY_FIELDS),
                  lambda row: row["ID"], f"{score_id} frequencies")
    if freq.keys() != pool.keys():
        raise ValueError("PLINK frequency report differs from the matched benchmark variants")
    for snp, locus in pool.items():
        row = freq[snp]
        if (row["#CHROM"], row["REF"], row["ALT"]) != (locus.chromosome, locus.ref, locus.alt):
            raise ValueError(f"PLINK frequency alleles differ for {snp}")
        observed = int(row["OBS_CT"])
        if not 0 <= observed <= 2 * len(reference):
            raise ValueError(f"Invalid PLINK frequency count for {snp}")
        if observed and not 0 <= float(row["ALT_FREQS"]) <= 1:
            raise ValueError(f"Invalid PLINK frequency for {snp}")
    variants = []
    for row in audit:
        if row["reason"] != "matched":
            continue
        snp = row["reference_id"]
        if int(freq[snp]["OBS_CT"]) == 0:
            row["reason"] = "no_reference_dosage_for_imputation"
            continue
        row["reason"] = "used"
        variants.append({"ID": snp, "ALLELE": row["counted_allele"], score_id: row["effect_weight"]})
    if not variants:
        if chromosome is not None:
            return {}, 0
        raise ValueError("No benchmark variants with observed dosages in the frozen reference samples")
    _tsv(stage / "weights.tsv", ("ID", "ALLELE", score_id), variants)
    _tsv(stage / "frequencies.afreq", FREQUENCY_FIELDS, (freq[row["ID"]] for row in variants))
    command = [
        plink, "--pfile", "subset", "--read-freq", "frequencies.afreq", "--error-on-freq-calc",
        "--score", "weights.tsv", "1", "2", "3", "header-read", "list-variants",
        "cols=fid,denom,scoresums", "--out", "benchmark",
    ]
    commands.append(command)
    result = _run_plink(command, cwd=stage)
    used = (stage / "benchmark.sscore.vars").read_text().splitlines()
    if "skipped" in result.stderr.lower() or len(used) != len(variants) or set(used) != {
        row["ID"] for row in variants
    }:
        raise ValueError("PLINK used a different variant set than the benchmark weights")
    sum_column = f"{score_id}_SUM"
    scores = _read_plink_samples(stage / "benchmark.sscore", (sum_column, "DENOM"), selected)
    if any(int(row["DENOM"]) != 2 * len(used) or not math.isfinite(float(row[sum_column]))
           for row in scores.values()):
        raise ValueError(f"Invalid {score_id} sums or allele counts")
    return {sample: float(row[sum_column]) for sample, row in scores.items()}, len(used)


def _calculate_position_batches(work, stage, source_rows, plink, files, selected, reference, commands,
                                score_id, expected_digest):
    batches = _prepare_position_batches(work, source_rows, files["pvar"][0], expected_digest)
    exclusions = Counter()
    partial_scores = []
    total = used = 0
    for chrom in batches:
        with (work / f"published-{chrom}.tsv").open(newline="") as handle:
            audit = list(csv.DictReader(handle, delimiter="\t"))
        if not audit:
            continue
        pool = _match_position_batch(audit, work / f"reference-{chrom}.tsv", chrom)
        if pool:
            with tempfile.TemporaryDirectory(prefix=f"chr{chrom}-", dir=work) as scratch:
                scores, count = _calculate(
                    Path(scratch), plink, files, pool, audit, selected, reference, commands, score_id,
                    chromosome=chrom,
                )
            if count:
                partial_scores.append(scores)
                used += count
        total += len(audit)
        exclusions.update(row["reason"] for row in audit if row["reason"] != "used")
        _tsv(stage / f"variant_audit_{chrom}.tsv.gz", AUDIT_FIELDS, audit)
    scores = (
        {sample: math.fsum(batch[sample] for batch in partial_scores) for sample in selected}
        if used else {}
    )
    return scores, used, total, exclusions


def run_benchmark(
    standardized: Path, output: Path, score_id: str, score_file: Path | None = None,
    *, legacy_agreement: bool = False,
) -> dict:
    """Calculate published-weight sums and report tie-aware agreement on the frozen IDs."""
    benchmark = BENCHMARKS[score_id]
    score_file = score_file or (
        REPO_ROOT / "published_PGS" / benchmark.primary_domain / f"{score_id}_hmPOS_GRCh38.txt.gz"
    )
    standardized = standardized.resolve(strict=True)
    step13_raw = (standardized / "manifest.json").read_bytes()
    step13 = json.loads(step13_raw)
    eligibility = Path(step13["step11_checkpoint"]).resolve(strict=True)
    raw_scores = Path(step13["step12_checkpoint"]).resolve()
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new {score_id} benchmark directory: {output}")
    output = output.resolve()
    if any(output.is_relative_to(folder) or folder.is_relative_to(output)
           for folder in (standardized, raw_scores, eligibility)):
        raise ValueError("Benchmark output must be separate from the Steps 11–13 checkpoints")
    upstream, digest, snapshots, selected, _, _, _ = _read_checkpoint(eligibility)
    if step13["step11_manifest_sha256"] != digest or upstream["settings"]["reference_build"] != "GRCh38":
        raise ValueError("Benchmark requires the GRCh38 reference sealed by Step 11 and used by Step 13")
    study = _study_scores(standardized, step13, upstream, selected, benchmark)
    reference = {_sample_id(row) for row in _read_tsv(
        snapshots[SAMPLE_FILES[1]], eligibility / SAMPLE_FILES[1], ("FID", "IID"),
    )}
    files = {ext: _snapshot(Path(entry["path"])) for ext, entry in upstream["reference"].items()}
    score_file = score_file.resolve(strict=True)
    source = score_file.read_bytes()
    source_rows = _read_published(source, score_id)
    if not benchmark.position_batches:
        audit, pool, pvar_digest = _match_variants(source_rows, files["pvar"][0])
    for ext, (path, _) in files.items():
        if ext == "pvar" and benchmark.position_batches:
            continue
        with path.open("rb") as handle:
            observed = pvar_digest if ext == "pvar" else sha256_file(handle)
        if observed != upstream["reference"][ext]["sha256"]:
            raise ValueError(f"{path}: reference fingerprint differs from the Step 11 manifest")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pgs-benchmark-", dir=output.parent) as scratch:
        work = Path(scratch)
        stage = work / "result"
        stage.mkdir()
        commands = []
        plink, version = _check_plink()
        if benchmark.position_batches:
            scores, count, published_count, exclusions = _calculate_position_batches(
                work, stage, source_rows, plink, files, selected, reference, commands,
                score_id, upstream["reference"]["pvar"]["sha256"],
            )
        else:
            if not pool:
                raise ValueError(f"No {score_id} variants matched the frozen reference")
            scores, count = _calculate(
                work, plink, files, pool, audit, selected, reference, commands, score_id
            )
            published_count = len(audit)
            exclusions = Counter(row["reason"] for row in audit if row["reason"] != "used")
            audit_name = (
                "variant_audit.tsv"
                if benchmark.primary_domain == "pigmentation" else "variant_audit.tsv.gz"
            )
            _tsv(stage / audit_name, AUDIT_FIELDS, audit)
        if any(_snapshot(path) != (path, identity) for path, identity in files.values()):
            raise RuntimeError(f"Reference files changed during {score_id} scoring")
        published_column = f"{score_id.lower()}_raw"
        comparison_column = (f"{score_id.lower()}_{benchmark.direction_label}"
                             if benchmark.reverse_published_direction else published_column)
        methods = (*METHODS, "biological") if step13.get("biological") else METHODS
        published_orientation = -1 if benchmark.reverse_published_direction else 1
        orientation = published_orientation * (
            1 if benchmark.study_direction == benchmark.published_direction else -1
        )
        rows = {}
        for fid, iid in sorted(selected):
            value = scores.get((fid, iid))
            rows[fid, iid] = {"FID": fid, "IID": iid, published_column: value}
            if benchmark.reverse_published_direction:
                rows[fid, iid][comparison_column] = -value if value is not None else None

        correlations = []
        for domain, (model, retained, status) in study.items():
            suffix = f"_{domain}" if benchmark.additional_domains else ""
            for method in methods:
                column = f"{method}_{benchmark.direction_label}_z{suffix}"
                for sample, row in rows.items():
                    value = model.get(sample, {}).get(f"{method}_z")
                    row[column] = orientation * float(value) if value not in (None, "") else None
                if not count or status != "standardized":
                    agreement = {"method": method, "spearman_rho": None, "sample_count": len(rows),
                                 "status": status if status != "standardized" else "no_published_variants"}
                else:
                    agreement = _agreement_row(method, [row[column] for row in rows.values()],
                                               [row[comparison_column] for row in rows.values()])
                if not legacy_agreement:
                    agreement.update(primary_domain=domain, retained_snps=retained)
                correlations.append(agreement)
        if legacy_agreement:
            _tsv(stage / "agreement.tsv", AGREEMENT_FIELDS, correlations)
        _tsv(stage / "individual_scores.tsv", tuple(next(iter(rows.values()))), rows.values())
        metadata = {
            "status": "benchmark_complete", "interpretation": "Agreement with the published score",
            "trait": benchmark.phenotype,
            "published_higher_score_means": benchmark.published_direction,
            "study_higher_score_means": benchmark.study_direction,
            "study_orientation_multiplier": orientation,
            "published_orientation_multiplier": published_orientation,
            "comparison_direction": benchmark.direction_label,
            "method": "Spearman correlation with average ranks for ties",
            "score_id": score_id, "score_path": str(score_file),
            "score_sha256": _sha(source),
            "step13_manifest_sha256": _sha(step13_raw), "step11_manifest_sha256": digest,
            "published_variant_count": published_count, "used_variant_count": count,
            "exclusion_counts": dict(exclusions),
            "sample_count": len(selected), "reference_count": len(reference),
            "imputation": "Mean dosage from the frozen Step 11 reference samples, including nonfounders",
            "plink_version": version, "plink_commands": commands,
        }
        if not legacy_agreement:
            metadata["agreement"] = correlations
        _write_manifest(stage, metadata)
        _publish(stage, output)
    return metadata


def run_pgs001897_benchmark(standardized: Path, output: Path, score_file: Path | None = None) -> dict:
    """Retain the original skin-colour entry point and agreement table."""
    return run_benchmark(standardized, output, "PGS001897", score_file, legacy_agreement=True)


def _biological_agreement(standardized, benchmark_folder, published_manifest):
    score_id = published_manifest["score_id"]
    benchmark = BENCHMARKS[score_id]
    manifest = json.loads((standardized / "manifest.json").read_bytes())
    if (not manifest.get("biological")
            or manifest["step11_manifest_sha256"] != published_manifest["step11_manifest_sha256"]):
        raise ValueError("Biological scores and published scores must use the same frozen Step 11 checkpoint")
    eligibility = Path(manifest["step11_checkpoint"]).resolve(strict=True)
    upstream, digest, _, selected, *_ = _read_checkpoint(eligibility)
    if digest != manifest["step11_manifest_sha256"]:
        raise ValueError("Biological scores differ from the frozen Step 11 checkpoint")
    study, _, _ = _study_scores(
        standardized, manifest, upstream, selected, benchmark
    )[benchmark.primary_domain]
    name = "individual_scores.tsv"
    raw_column = f"{score_id.lower()}_raw"
    columns = {method: f"{method}_{benchmark.direction_label}_z" for method in METHODS}
    rows = _read_tsv(_sealed_file(benchmark_folder, published_manifest, name), benchmark_folder / name,
                     ("FID", "IID", raw_column, *columns.values()))
    scores = _index(rows, _sample_id, benchmark_folder)
    if scores.keys() != selected:
        raise ValueError("Biological scores and published scores use different participants")
    orientation = 1 if benchmark.study_direction == benchmark.published_direction else -1
    if any(float(scores[sample][column]) != orientation * float(study[sample][f"{method}_z"])
           for sample in selected for method, column in columns.items()):
        raise ValueError("Biological run did not reproduce the weighted and equal-weight benchmark inputs")
    ordered = sorted(selected)
    return _agreement_row(
        "biological",
        [orientation * float(study[s]["biological_z"]) if study[s]["biological_z"] else None
         for s in ordered],
        [float(scores[s][raw_column]) for s in ordered],
    )


def write_benchmark_summary(scores_root: Path) -> Path:
    """Rebuild the cross-trait summary from benchmark checkpoints and evidence gaps."""
    root = scores_root.resolve(strict=True)
    manifests = set(root.glob("*/benchmarks/*/manifest.json"))
    legacy = root / "skin_colour_pgs001897/pgs001897/manifest.json"
    if legacy.is_file():
        manifests.add(legacy)
    rows = []
    for path in sorted(manifests):
        metadata = json.loads(path.read_bytes())
        if metadata.get("status") != "benchmark_complete":
            continue
        score_id = metadata["score_id"]
        benchmark = BENCHMARKS[score_id]
        agreements = metadata.get("agreement")
        if agreements is None:
            name = "agreement.tsv"
            agreements = _read_tsv(
                _sealed_file(path.parent, metadata, name), path.parent / name, AGREEMENT_FIELDS,
            )
        groups = defaultdict(list)
        for row in agreements:
            groups[row.get("primary_domain", benchmark.primary_domain)].append(row)
        if set(groups) != set(benchmark.domains):
            raise ValueError(f"Unexpected agreement domains in {path.parent}")
        for domain, domain_agreements in groups.items():
            methods = sorted(row["method"] for row in domain_agreements)
            if methods not in (sorted(METHODS), sorted((*METHODS, "biological"))):
                raise ValueError(f"Expected one agreement row per scoring method in {path.parent}")
            trait_folder = path.parent.parent if path == legacy else path.parent.parent.parent
            biological = trait_folder / "biological" / "13_standardized"
            if (
                not benchmark.additional_domains and "biological" not in methods
                and (biological / "manifest.json").is_file()
            ):
                domain_agreements.append(_biological_agreement(biological.resolve(), path.parent, metadata))
            for row in domain_agreements:
                if int(row["sample_count"]) != metadata["sample_count"]:
                    raise ValueError(f"Agreement sample count differs from the manifest in {path.parent}")
                rows.append({
                    **row, "trait": metadata.get("trait") or benchmark.phenotype, "primary_domain": domain,
                    "published_pgs": score_id, "benchmark_path": path.parent.relative_to(root).as_posix(),
                    "published_variants": metadata["published_variant_count"],
                    "used_published_variants": metadata["used_variant_count"],
                })
    completed = {(row["published_pgs"], row["primary_domain"]) for row in rows}
    for path in sorted(root.glob("*/manifest.json")):
        gap = json.loads(path.read_bytes())
        if gap.get("status") != "benchmark_evidence_gap":
            continue
        score_id = gap["score_id"]
        benchmark = BENCHMARKS[score_id]
        for domain in benchmark.domains:
            if (score_id, domain) not in completed:
                rows.extend({
                    "trait": benchmark.phenotype, "primary_domain": domain, "published_pgs": score_id,
                    "method": method, "status": "evidence_gap", "detail": gap["reason"],
                    "published_variants": gap["published_variant_count"],
                    "benchmark_path": path.parent.relative_to(root).as_posix(),
                } for method in (*METHODS, "biological"))
    if not rows:
        raise ValueError(f"No benchmark results found under {root}")
    indexed = _index(
        rows, lambda row: (row["trait"], row["primary_domain"], row["published_pgs"], row["method"]),
        "Benchmark summary",
    )
    output = root / "benchmark_summary.tsv"
    with tempfile.TemporaryDirectory(prefix=".benchmark-summary-", dir=root) as scratch:
        staged = Path(scratch) / output.name
        with staged.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, SUMMARY_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(indexed[key] for key in sorted(indexed))
        staged.replace(output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--standardized-input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--score-id", choices=BENCHMARKS)
    parser.add_argument("--score-file", type=Path)
    parser.add_argument("--summary-root", type=Path,
                        help="Rebuild benchmark_summary.tsv under this score root")
    args = parser.parse_args()
    if args.summary_root is not None:
        if any((args.standardized_input, args.output, args.score_id, args.score_file)):
            parser.error("--summary-root is a separate operation")
        print(write_benchmark_summary(args.summary_root))
        return
    if args.standardized_input is None or args.output is None:
        parser.error("Benchmark scoring requires --standardized-input and --output")
    score_id = args.score_id or "PGS001897"
    result = run_benchmark(
        args.standardized_input, args.output, score_id, args.score_file,
        legacy_agreement=args.score_id is None,
    )
    print(f"{score_id} used {result['used_variant_count']} of {result['published_variant_count']} variants")


if __name__ == "__main__":
    main()
