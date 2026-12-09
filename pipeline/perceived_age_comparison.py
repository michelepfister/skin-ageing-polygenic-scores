"""Score the fixed genome-wide leads and measure agreement on the frozen EUR sample."""

from __future__ import annotations

import json
import math
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, pstdev

import numpy as np

from pipeline import config
from pipeline.perceived_age_source import digest, read_rows, write_json
from pipeline.score_eligibility import _dosages, _ld_clump, _ld_pair, _tsv, _variant_qc
from scripts.thesis_figures import METHODS, bootstrap_spearman, fisher_ci, percentile_ci, spearman

REPS = 10_000
SEED = 20261207
LD_R2 = 0.2
WINDOW_KB = 500
LD_FIELDS = ("ld_index_snp", "ld_index_pvalue", "ld_distance_bp", "ld_r2", "ld_joint_observed")


def sample_ids(path):
    rows = read_rows(path)
    ids = sorted((r["FID"], r["IID"]) for r in rows)
    if len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate sample ID in {path}")
    return ids


def benchmark_weights(rows, pool, dosage, ids):
    significant = [row for row in rows if int(row["significant"])]
    usable = {r["SNP"]: pool[r["SNP"]] for r in significant if not r["reason"]}
    metrics = _variant_qc(usable, dosage, ids, ids, 0.98)
    audit = []
    for source in significant:
        snp = source["SNP"]
        row = dict(SNP=snp, source_row=source["source_row"], discovery_pvalue=source["P_BOLT_LMM_INF"],
                   weighted_weight=source["LOG_OR"], reason=source["reason"], qc_pass=0)
        audit.append(row)
        if row["reason"]:
            continue
        counts, ref_freq, reason = metrics[snp]
        locus = pool[snp]
        counted = source["effect_allele"]
        row.update(counts, reason=reason, qc_pass=int(not reason), variant_key=locus.key("GRCh38"),
                   counted_allele=counted, ref=locus.ref, alt=locus.alt, chromosome=locus.chromosome,
                   position=locus.position, domain_rank=1, analysis_id="haworth",
                   phenotype="Youthful appearance (self-reported)", primary_domain="genome_wide",
                   frequency=(ref_freq if counted == locus.ref or ref_freq is None else 1 - ref_freq))
    # A common rank makes the existing clumper order leads by discovery p, then canonical variant key.
    _ld_clump(audit, usable, dosage, ids, LD_R2, WINDOW_KB)
    weights = sorted((row for row in audit if row["reason"] == "retained"),
                     key=lambda row: row["variant_key"])
    return weights, audit


def overlap(weights, members, pool, dosage, ids):
    """Classify original leads, prioritizing an exact match over a nearby proxy."""
    removed = {}
    for row in weights:
        snp = row["SNP"]
        if snp in members:
            removed[snp] = dict(reason="direct", domain_snp=snp, r2=1, distance_bp=0)
            continue
        locus = pool[snp]
        for member in sorted(members):
            other = pool[member]
            distance = abs(locus.position - other.position)
            if locus.chromosome != other.chromosome or distance > WINDOW_KB * 1000:
                continue
            r2, _ = _ld_pair(snp, member, ids, dosage)
            if r2 is None:
                removed.setdefault(snp, dict(reason="ld_unevaluable", domain_snp=member, r2=None,
                                             distance_bp=distance))
            elif r2 >= LD_R2:
                removed[snp] = dict(reason="proxy", domain_snp=member, r2=r2, distance_bp=distance)
                break
    return removed


def raw_scores(weights, dosage, ids):
    if not weights:
        return np.full(len(ids), np.nan)
    def contribution(row, calls):
        value = calls[row["SNP"]]
        if value is None:
            value = 2 * row["frequency"]
        elif row["counted_allele"] != row["ref"]:
            value = 2 - value
        return value * float(row["weighted_weight"])

    return np.array([math.fsum(contribution(row, dosage[key]) for row in weights) for key in ids])


def standardize(values):
    if not np.isfinite(values).all() or len(values) < 2 or np.ptp(values) == 0:
        return np.full(len(values), np.nan)
    return (values - mean(values)) / pstdev(values)


def comparison_stats(scores, benchmark, base):
    available = {method: values for method, values in scores.items()
                 if np.isfinite(values).all() and np.ptp(values) > 0}
    if not np.isfinite(benchmark).all() or np.ptp(benchmark) == 0:
        available = {}
    draws = (bootstrap_spearman(benchmark, available, REPS, np.random.default_rng(SEED))
             if available else {})
    corrs = {method: spearman(values, benchmark) for method, values in available.items()}
    rows = []
    for method in METHODS:
        if not base["domain_snps"]:
            status = "empty_domain"
        elif not base["benchmark_snps"]:
            status = "empty_benchmark"
        elif method not in available:
            status = "constant_or_unavailable_score"
        else:
            status = "defined"
        row = dict(base, method=method, status=status)
        if method in available:
            rho = corrs[method]
            row["rho"] = rho
            row["rho_ci_low"], row["rho_ci_high"] = fisher_ci(rho, len(benchmark))
            row["bootstrap_low"], row["bootstrap_high"] = percentile_ci(draws[method])
            row["valid_draws"] = int(np.isfinite(draws[method]).sum())
            if method != "weighted" and "weighted" in available:
                delta = draws[method] - draws["weighted"]
                row["delta_vs_weighted"] = rho - corrs["weighted"]
                row["delta_low"], row["delta_high"] = percentile_ci(delta)
                row["valid_paired_draws"] = int(np.isfinite(delta).sum())
        rows.append(row)
    return rows


def compare(output, reference, rows, pool, source_manifest):
    ids = sample_ids(output / "step7/11_eligibility/reference_samples.tsv")
    if len(ids) < 2:
        raise ValueError("The domain run did not yield at least two frozen reference individuals")
    for panel in ("step7", "step9"):
        for name in ("reference_samples.tsv", "selected_samples.tsv"):
            if sample_ids(output / panel / "11_eligibility" / name) != ids:
                raise ValueError(f"{panel} sample IDs differ from the primary frozen sample")
    paths = {ext: Path(f"{reference}.{ext}") for ext in ("pvar", "pgen", "psam")}
    snapshots = json.loads((output / "step7/11_eligibility/upstream_manifest.json").read_text())["reference"]
    if snapshots["pvar"]["sha256"] != source_manifest["pvar_sha256"]:
        raise ValueError("Reference PVAR changed after harmonization")
    with tempfile.TemporaryDirectory(dir=output) as work:
        dosage, _ = _dosages(Path(work), paths, pool, set(ids), config.PLINK2_EXECUTABLE)
    if any(digest(path) != snapshots[ext]["sha256"] for ext, path in paths.items()):
        raise ValueError("Genotype reference changed during comparison")
    weights, audit = benchmark_weights(rows, pool, dosage, ids)
    weight_fields = ("SNP", "counted_allele", "weighted_weight", "variant_key", "chromosome", "position",
                     "ref", "alt", "frequency", "discovery_pvalue", "source_row")
    _tsv(output / "benchmark_weights.tsv", weight_fields, weights)
    _tsv(output / "benchmark_variant_audit.tsv", (*weight_fields, "R_call_rate", "qc_pass", "reason",
                                                 *LD_FIELDS), audit)
    full = raw_scores(weights, dosage, ids)
    persons = []
    removed_rows = []
    agreements = []
    for panel in ("step7", "step9"):
        folder = output / panel
        models = read_rows(folder / "11_eligibility/model_summary.tsv")
        groups = defaultdict(dict)
        for r in read_rows(folder / "13_standardized/individual_scores.tsv"):
            sample = r["FID"], r["IID"]
            group = groups[r["primary_domain"]]
            if sample in group:
                raise ValueError("Duplicate per-person domain score")
            group[sample] = r
        for model in models:
            domain = model["primary_domain"]
            variants = (read_rows(folder / "11_eligibility" / model["model_file"])
                        if model["model_file"] else [])
            members = {r["SNP"] for r in variants}
            if len(members) != int(model["retained"]):
                raise ValueError("Retained variant count disagrees with model")
            group = groups[domain]
            if members and sorted(group) != ids:
                raise ValueError(f"Individual scores missing for {panel}/{domain}")
            scores = {}
            for method in METHODS:
                if members:
                    # Use Step 13's z-scores. With one shared biological multiplier, Step 13 copies
                    # weighted_z into biological_z instead of re-standardizing PLINK-rounded sums.
                    existing = [group[k][method + "_z"] for k in ids]
                    if all(existing):
                        scores[method] = np.array([float(value) for value in existing])
                    else:
                        values = np.array([float(group[k][method + "_raw"]) for k in ids])
                        scores[method] = standardize(values)
                    if method != "biological" and all(existing):
                        recomputed = standardize(np.array([float(group[k][method + "_raw"]) for k in ids]))
                        if not np.allclose(recomputed, scores[method], rtol=0, atol=1e-9):
                            raise ValueError("Domain standardization differs from Step 13")
            removed = overlap(weights, members, pool, dosage, ids)
            removed_rows.extend(dict(panel=panel, domain=domain, benchmark_snp=snp, **match)
                                for snp, match in removed.items())
            remaining = [r for r in weights if r["SNP"] not in removed]
            trimmed = raw_scores(remaining, dosage, ids) if removed else full
            counts = Counter(r["reason"] for r in removed.values())
            for label, values in (("full", full), ("overlap_removed", trimmed)):
                adjusted = label == "overlap_removed"
                z = standardize(values)
                base = dict(panel=panel, domain=domain, benchmark=label, sample_count=len(ids),
                            candidates=model["candidates"],
                            matched=source_manifest["exact_matches"][panel].get(domain, 0),
                            verified=model["verified"], qc_passing=model["qc_passing"],
                            domain_snps=len(members),
                            benchmark_snps=len(remaining) if adjusted else len(weights),
                            direct_removed=counts["direct"] if adjusted else 0,
                            proxy_removed=counts["proxy"] if adjusted else 0,
                            unevaluable_removed=counts["ld_unevaluable"] if adjusted else 0)
                agreements.extend(comparison_stats(scores, z, base))
                if members:
                    for i, (fid, iid) in enumerate(ids):
                        persons.append(dict(panel=panel, domain=domain, benchmark=label, FID=fid, IID=iid,
                                            benchmark_raw=values[i], benchmark_z=z[i],
                                            **{m + "_z": scores[m][i] for m in METHODS}))
    _tsv(output / "overlap_audit.tsv", ("panel", "domain", "benchmark_snp", "domain_snp", "reason",
                                       "distance_bp", "r2"), removed_rows)
    _tsv(output / "individual_scores.tsv", ("panel", "domain", "benchmark", "FID", "IID", "benchmark_raw",
                                            "benchmark_z", *(m + "_z" for m in METHODS)), persons)
    _tsv(output / "agreement.tsv", tuple(dict.fromkeys(k for r in agreements for k in r)), agreements)
    verify_agreement(output)
    write_summary(output, agreements, len(weights), len(ids))
    write_json(output / "manifest.json", dict(
        status="complete", phenotype_direction="younger-looking",
        benchmark="study-derived Haworth significant leads",
        clumping=dict(r2=LD_R2, window_kb=WINDOW_KB, ordering="discovery p then canonical variant key"),
        bootstrap_replicates=REPS, bootstrap_seed=SEED, reference=snapshots,
        source=source_manifest, samples=len(ids), retained_leads=len(weights),
        outputs_sha256={str(p.relative_to(output)): digest(p)
                        for p in sorted(output.rglob("*")) if p.is_file()},
    ))


def verify_agreement(output):
    groups = defaultdict(list)
    for row in read_rows(output / "individual_scores.tsv"):
        groups[row["panel"], row["domain"], row["benchmark"]].append(row)
    for row in read_rows(output / "agreement.tsv"):
        if row["status"] != "defined":
            continue
        people = groups[row["panel"], row["domain"], row["benchmark"]]
        rho = spearman([r[row["method"] + "_z"] for r in people], [r["benchmark_z"] for r in people])
        if len(people) != int(row["sample_count"]) or not math.isclose(rho, float(row["rho"]), abs_tol=1e-12):
            raise ValueError("Saved individual scores do not reproduce the reported correlation")


def write_summary(output, rows, leads, samples):
    lines = ["# Perceived-youthfulness score agreement", "",
             f"The genome-wide benchmark uses {leads} leads. "
             f"All comparisons use {samples} EUR reference people.",
             "Higher scores point toward self-reported youthful appearance.", "",
             "## Primary Step 7 comparison", "",
             "| Domain | SNPs | GWAS-weighted ρ | Equal ρ | Biological ρ | Biological − weighted (95% CI) | "
             "Weighted ρ after overlap removal |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    by_key = {(r["domain"], r["benchmark"], r["method"]): r for r in rows if r["panel"] == "step7"}
    def number(row, field):
        return f"{row[field]:.4f}" if field in row else "—"

    for domain in sorted({k[0] for k in by_key}, key=lambda d: (d != "pigmentation", d)):
        w, e, b = (by_key[domain, "full", method] for method in METHODS)
        trimmed = by_key[domain, "overlap_removed", "weighted"]
        lines.append(f"| {domain.replace('_', ' ')} | {w['domain_snps']} | {number(w, 'rho')} | "
                     f"{number(e, 'rho')} | {number(b, 'rho')} | {number(b, 'delta_vs_weighted')} "
                     f"({number(b, 'delta_low')}, {number(b, 'delta_high')}) | {number(trimmed, 'rho')} |")
    lines.extend(["", "Intervals for method differences use paired resampling of the same people. "
                  "The full and domain-restricted models share discovery estimates. These correlations "
                  "measure score agreement in the reference sample. Assessing prediction requires "
                  "independent participants with observed perceived age.", "",
                  "The agreement table includes both panels, overlap-removed results for all three methods, "
                  "the selection counts, intervals, and reasons for unestimable comparisons.", ""])
    (output / "summary.md").write_text("\n".join(lines))
