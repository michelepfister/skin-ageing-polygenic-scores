"""Extract the Haworth GWAS rows and map single-base coordinates to the EUR reference."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

from pipeline.gwas_effects import RSID
from pipeline.score_eligibility import AUTOSOMES, BASES, COMPLEMENT, _harmonise, _scan_pvar, _tsv
from pipeline.utils import sha256_file

CHAIN_SHA256 = "5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d"
DATA_URL = "https://data.bris.ac.uk/data/dataset/21crwsnj4xwjm2g4qi8chathha"
HEADER = ("SNP CHR BP ALLELE1 ALLELE0 A1FREQ INFO P_BOLT_LMM_INF LOG_OR LOG_SE "
          "N_0 N_0.5 N_1 N_EFFECTIVE").split()
P_LIMIT = 5e-8
INFO_MIN = 0.8


def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    with path.open("rb") as handle:
        return sha256_file(handle)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def extract(source, candidates):
    """Keep the small union and detect repeated rsIDs even outside the selected rows."""
    wanted = {snp.encode() for snp in candidates}
    seen, duplicate = set(), set()
    selected = []
    source_hash = hashlib.sha256()
    n = 0
    with source.open("rb") as handle:
        header = handle.readline()
        source_hash.update(header)
        if header.decode().split() != HEADER:
            raise ValueError("Unexpected perceived-age source columns")
        for n, raw in enumerate(handle, 1):
            source_hash.update(raw)
            fields = raw.split()
            if len(fields) != len(HEADER):
                raise ValueError(f"Malformed source data row {n}")
            snp = fields[0]
            if snp.startswith(b"rs") and snp[2:].isdigit():
                number = int(snp[2:])
                if number in seen:
                    duplicate.add(snp)
                seen.add(number)
            p = float(fields[7])
            if snp in wanted or 0 <= p < P_LIMIT:
                row = dict(zip(HEADER, (v.decode() for v in fields)))
                selected.append(dict(row, source_row=n, significant=int(0 <= p < P_LIMIT)))
    for row in selected:
        row["reason"] = source_reason(row, row["SNP"].encode() in duplicate)
    return selected, n, source_hash.hexdigest()


def source_reason(row, duplicate):
    if duplicate:
        return "duplicate_source_id"
    if not RSID.fullmatch(row["SNP"]) or row["CHR"] not in AUTOSOMES or int(row["BP"]) < 1:
        return "unsupported_source_identity"
    ea, oa = row["ALLELE1"], row["ALLELE0"]
    if ea == oa or not {ea, oa} <= BASES:
        return "unsupported_source_alleles"
    if not 0 <= float(row["P_BOLT_LMM_INF"]) <= 1 or not 0 <= float(row["A1FREQ"]) <= 1:
        return "invalid_pvalue_or_frequency"
    beta = float(row["LOG_OR"])
    if not math.isfinite(beta) or beta == 0:
        return "invalid_or_zero_effect"
    if not INFO_MIN <= float(row["INFO"]) <= 1:
        return "low_or_invalid_info"
    if ea.translate(COMPLEMENT) == oa:
        return "unresolved_palindromic_strand"
    return ""


def map_points(chain, points):
    """Intersect sorted 0-based points with UCSC target (hg19) blocks; return 1-based hg38 hits."""
    by_chrom = defaultdict(list)
    for chrom, pos in set(points):
        by_chrom["chr" + chrom].append(pos - 1)
    for positions in by_chrom.values():
        positions.sort()
    hits = defaultdict(list)
    with gzip.open(chain, "rt") as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                _, _, source, _, source_strand, start, _, target, size, strand, offset, _, _ = fields
                if source_strand != "+" or strand not in {"+", "-"}:
                    raise ValueError("Unexpected chain orientation")
                left, right, target_size = int(start), int(offset), int(size)
                positions = by_chrom.get(source, [])
                continue
            length = int(fields[0])
            lo = bisect_left(positions, left)
            hi = bisect_left(positions, left + length, lo)
            for pos in positions[lo:hi]:
                mapped = right + pos - left
                target_pos = mapped + 1 if strand == "+" else target_size - mapped
                hits[source.removeprefix("chr"), pos + 1].append(
                    (target.removeprefix("chr"), target_pos, strand))
            if len(fields) == 3:
                left += length + int(fields[1])
                right += length + int(fields[2])
    return hits


def harmonize(rows, chain, reference):
    usable = [r for r in rows if not r["reason"]]
    hits = map_points(chain, [(r["CHR"], int(r["BP"])) for r in usable])
    targets = {}
    for row in usable:
        mapped = hits[row["CHR"], int(row["BP"])]
        if len(mapped) != 1 or mapped[0][0] not in AUTOSOMES:
            row["reason"] = "missing_or_ambiguous_remap"
            continue
        chrom, pos, strand = mapped[0]
        ea, oa = row["ALLELE1"], row["ALLELE0"]
        if strand == "-":
            ea, oa = ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)
        row.update(chromosome=chrom, position=pos, strand=strand, effect_allele=ea, other_allele=oa)
        targets[row["SNP"]] = (chrom, pos, ea, oa)
    records, identities, reference_hash, _ = _scan_pvar(
        Path(f"{reference}.pvar"), set(targets), {value[:2] for value in targets.values()}, "GRCh38",
    )
    pool = {}
    for row in usable:
        snp = row["SNP"]
        if snp in targets:
            locus, _, _, reason = _harmonise(targets[snp], records[snp], identities, True)
            row["reason"] = reason
            if locus:
                pool[snp] = locus
                row.update(ref=locus.ref, alt=locus.alt, variant_key=locus.key("GRCh38"))
    return pool, reference_hash


def prepare_source(source, chain, reference, panels, directory):
    if digest(chain) != CHAIN_SHA256:
        raise ValueError("Expected the documented UCSC hg19ToHg38.over.chain.gz checksum")
    rows, count, checksum = extract(source, panels["step7"])
    pool, pvar_hash = harmonize(rows, chain, reference)
    for row in rows:
        for name, members in panels.items():
            row[name] = int(row["SNP"] in members)
    _tsv(directory / "source_audit.tsv", (*HEADER, "source_row", "significant", *panels, "chromosome",
         "position", "strand", "effect_allele", "other_allele", "ref", "alt", "variant_key", "reason"), rows)
    effects = [dict(rsid=r["SNP"], chromosome=r["CHR"], base_pair_location=r["BP"],
                    effect_allele=r["ALLELE1"],
                    other_allele=r["ALLELE0"], p_value=r["P_BOLT_LMM_INF"], beta=r["LOG_OR"],
                    effect_allele_frequency=r["A1FREQ"], source_row=r["source_row"])
               for r in rows if r["step7"] and not source_reason(r, r["reason"] == "duplicate_source_id")]
    columns = ("rsid", "chromosome", "base_pair_location", "effect_allele", "other_allele",
               "p_value", "beta", "effect_allele_frequency", "source_row")
    _tsv(directory / "effects.tsv", columns, effects)
    settings = dict(analysis_id="haworth_32339537", phenotype="Youthful appearance (self-reported)",
                    higher_phenotype_means="Others say the participant looks younger than their age",
                    ancestry="European", build="GRCh37", units="log_odds", model="additive_per_allele",
                    effect_type="log_odds_beta", source_file="effects.tsv",
                    source_sha256=digest(directory / "effects.tsv"),
                    source_url=DATA_URL, original_sha256=checksum,
                    verification_evidence="Haworth et al. PMID 32339537 and Bristol release README. "
                    "ALLELE1 is the counted allele. LOG_OR is signed. Younger=1, about age=0.5, older=0.")
    write_json(directory / "study.json", settings)
    matched = {r["SNP"] for r in rows}
    counts = {name: dict(Counter(v["PRIMARY_DOMAIN"] for snp, v in members.items() if snp in matched))
              for name, members in panels.items()}
    manifest = dict(source=str(source), source_sha256=checksum, source_rows=count, exact_matches=counts,
                    significant_rows=sum(r["significant"] for r in rows), chain_sha256=CHAIN_SHA256,
                    pvar_sha256=pvar_hash, info_min=INFO_MIN, p_exclusive=P_LIMIT)
    write_json(directory / "source_manifest.json", manifest)
    return rows, pool, manifest
