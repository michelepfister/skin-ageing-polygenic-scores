"""Tests for the Haworth perceived-age source, orchestration and comparison modules."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
from statistics import pstdev

import numpy as np
import pytest

from pipeline import config, perceived_age
from pipeline import perceived_age_comparison as comparison
from pipeline import perceived_age_source as source
from pipeline.score_eligibility import Locus, _tsv
from tests.test_score_eligibility import read_tsv

# --------------------------------------------------------------------------- fixtures


def source_row(snp, chrom, bp, a1, a0, p, beta="0.05", info="0.95", freq="0.3"):
    return dict(SNP=snp, CHR=chrom, BP=bp, ALLELE1=a1, ALLELE0=a0, A1FREQ=freq, INFO=info,
                P_BOLT_LMM_INF=p, LOG_OR=beta, LOG_SE="0.01", N_0="100", **{"N_0.5": "200"},
                N_1="300", N_EFFECTIVE="500")


def write_source(path, rows):
    lines = [" ".join(source.HEADER)]
    lines.extend(" ".join(str(row[column]) for column in source.HEADER) for row in rows)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_chain(path):
    """hg19 -> hg38 test chain.

    chr1: [100, 150) -> chr1 [500, 550) and [160, 200) -> chr1 [560, 600); [150, 160) is a gap.
    chr2: [10, 20) -> chr3 on the minus strand, query start 100 of size 500.
    chr1: [300, 310) maps to both chr5 and chr6 (ambiguous).
    """
    text = (
        "chain 1 chr1 1000 + 100 200 chr1 2000 + 500 600 1\n50 10 10\n40\n\n"
        "chain 1 chr2 1000 + 10 20 chr3 500 - 100 110 2\n10\n\n"
        "chain 1 chr1 1000 + 300 310 chr5 1000 + 0 10 3\n10\n\n"
        "chain 1 chr1 1000 + 300 310 chr6 1000 + 0 10 4\n10\n\n"
    )
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


def write_pvar(prefix):
    prefix.with_suffix(".pvar").write_text(
        "##fileformat=PVARv1.0\n#CHROM\tPOS\tID\tREF\tALT\n"
        "1\t501\trs1\tG\tA\n"
        "3\t400\trs7\tT\tG\n"
        "1\t561\trs2\tC\tG\n"
    )
    return prefix


def mapped_row(snp, chrom, bp, a1, a0, reason=""):
    return dict(SNP=snp, CHR=chrom, BP=bp, ALLELE1=a1, ALLELE0=a0, reason=reason)


# --------------------------------------------------------------------------- source


def test_extract_selects_candidates_and_genome_wide_leads(tmp_path):
    rows = [
        source_row("rs1", "1", "101", "A", "G", "1e-10"),
        source_row("rs2", "1", "161", "A", "C", "0.2"),
        source_row("rs3", "1", "500", "A", "G", "0.5"),
        source_row("rs4", "1", "600", "A", "G", "1e-9"),
        source_row("rs6", "1", "700", "A", "G", "5e-8"),  # the threshold is exclusive
        source_row("rs4", "2", "700", "A", "G", "0.9"),  # repeated outside the selection
    ]
    path = write_source(tmp_path / "haworth.txt", rows)
    selected, count, checksum = source.extract(path, {"rs2"})
    assert [r["SNP"] for r in selected] == ["rs1", "rs2", "rs4"]
    assert [r["source_row"] for r in selected] == [1, 2, 4]
    assert [r["significant"] for r in selected] == [1, 0, 1]
    assert [r["reason"] for r in selected] == ["", "", "duplicate_source_id"]
    assert count == 6
    assert checksum == hashlib.sha256(path.read_bytes()).hexdigest()


def test_extract_rejects_unexpected_layout(tmp_path):
    wrong = tmp_path / "wrong.txt"
    wrong.write_text("SNP CHR BP\nrs1 1 100\n")
    with pytest.raises(ValueError, match="columns"):
        source.extract(wrong, set())
    short = write_source(tmp_path / "short.txt", [])
    with short.open("a") as handle:
        handle.write("rs1 1 100\n")
    with pytest.raises(ValueError, match="Malformed source data row 1"):
        source.extract(short, set())


@pytest.mark.parametrize(("change", "duplicate", "reason"), [
    ({}, False, ""),
    ({}, True, "duplicate_source_id"),
    ({"SNP": "1:101_A_G"}, False, "unsupported_source_identity"),
    ({"CHR": "X"}, False, "unsupported_source_identity"),
    ({"ALLELE0": "A"}, False, "unsupported_source_alleles"),
    ({"ALLELE1": "AT"}, False, "unsupported_source_alleles"),
    ({"A1FREQ": "1.2"}, False, "invalid_pvalue_or_frequency"),
    ({"LOG_OR": "0"}, False, "invalid_or_zero_effect"),
    ({"LOG_OR": "nan"}, False, "invalid_or_zero_effect"),
    ({"INFO": "0.79"}, False, "low_or_invalid_info"),
    ({"INFO": "0.8"}, False, ""),
    ({"ALLELE1": "A", "ALLELE0": "T"}, False, "unresolved_palindromic_strand"),
])
def test_source_reason(change, duplicate, reason):
    row = {**source_row("rs1", "1", "101", "A", "G", "1e-10"), **change}
    assert source.source_reason(row, duplicate) == reason


def test_map_points_handles_blocks_gaps_minus_strand_and_ambiguity(tmp_path):
    chain = write_chain(tmp_path / "test.chain.gz")
    points = [("1", 101), ("1", 150), ("1", 151), ("1", 161), ("2", 11), ("1", 301)]
    hits = source.map_points(chain, points)
    assert hits["1", 101] == [("1", 501, "+")]
    assert hits["1", 150] == [("1", 550, "+")]
    assert hits["1", 151] == []  # falls in the gap between the two aligned blocks
    assert hits["1", 161] == [("1", 561, "+")]
    assert hits["2", 11] == [("3", 400, "-")]
    assert sorted(hits["1", 301]) == [("5", 1, "+"), ("6", 1, "+")]


def test_harmonize_maps_complements_and_audits(tmp_path):
    chain = write_chain(tmp_path / "test.chain.gz")
    reference = write_pvar(tmp_path / "reference")
    rows = [
        mapped_row("rs1", "1", "101", "A", "G"),
        mapped_row("rs7", "2", "11", "A", "C"),  # minus strand: A/C becomes T/G
        mapped_row("rs2", "1", "161", "A", "C"),  # reference has C/G
        mapped_row("rs8", "1", "151", "A", "G"),  # unmapped gap
        mapped_row("rs10", "1", "301", "A", "G"),  # two targets
        mapped_row("rs9", "1", "101", "A", "G", reason="low_or_invalid_info"),
    ]
    pool, pvar_hash = source.harmonize(rows, chain, reference)
    by_id = {row["SNP"]: row for row in rows}
    assert pool == {"rs1": Locus("1", 501, "G", "A"), "rs7": Locus("3", 400, "T", "G")}
    assert by_id["rs1"]["effect_allele"] == "A" and by_id["rs1"]["variant_key"] == "GRCh38:1:501:G:A"
    assert (by_id["rs7"]["effect_allele"], by_id["rs7"]["other_allele"], by_id["rs7"]["strand"]) == (
        "T", "G", "-")
    assert by_id["rs2"]["reason"] == "reference_allele_mismatch"
    assert by_id["rs8"]["reason"] == by_id["rs10"]["reason"] == "missing_or_ambiguous_remap"
    assert by_id["rs9"]["reason"] == "low_or_invalid_info" and "position" not in by_id["rs9"]
    assert pvar_hash == hashlib.sha256(reference.with_suffix(".pvar").read_bytes()).hexdigest()


def test_prepare_source_writes_step10_inputs(tmp_path, monkeypatch):
    chain = write_chain(tmp_path / "test.chain.gz")
    reference = write_pvar(tmp_path / "reference")
    path = write_source(tmp_path / "haworth.txt", [
        source_row("rs1", "1", "101", "A", "G", "1e-10", beta="-0.12"),
        source_row("rs7", "2", "11", "A", "C", "0.3"),
        source_row("rs2", "1", "161", "A", "C", "0.04"),
        source_row("rs5", "1", "170", "A", "G", "0.5", info="0.5"),
        source_row("rs3", "1", "151", "A", "G", "1e-9"),
        source_row("rs6", "1", "400", "A", "G", "0.9"),
    ])
    panels = {
        "step7": {"rs1": {"PRIMARY_DOMAIN": "pigmentation"}, "rs7": {"PRIMARY_DOMAIN": "pigmentation"},
                  "rs2": {"PRIMARY_DOMAIN": "inflammation"}, "rs5": {"PRIMARY_DOMAIN": "inflammation"}},
        "step9": {"rs1": {"PRIMARY_DOMAIN": "pigmentation"}},
    }
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(ValueError, match="checksum"):
        source.prepare_source(path, chain, reference, panels, out)

    monkeypatch.setattr(source, "CHAIN_SHA256", source.digest(chain))
    rows, pool, manifest = source.prepare_source(path, chain, reference, panels, out)
    assert set(pool) == {"rs1", "rs7"}
    effects = read_tsv(out / "effects.tsv")
    # Step 10 receives the original GRCh37 rows: ALLELE1 is counted and LOG_OR keeps its sign.
    assert [e["rsid"] for e in effects] == ["rs1", "rs7", "rs2"]
    first = effects[0]
    assert (first["effect_allele"], first["other_allele"], first["beta"]) == ("A", "G", "-0.12")
    assert effects[0]["base_pair_location"] == "101"
    study = json.loads((out / "study.json").read_text())
    assert study["build"] == "GRCh37" and study["source_sha256"] == source.digest(out / "effects.tsv")
    assert "younger" in study["higher_phenotype_means"]
    audit = {r["SNP"]: r for r in read_tsv(out / "source_audit.tsv")}
    assert set(audit) == {"rs1", "rs7", "rs2", "rs5", "rs3"}
    assert (audit["rs1"]["step7"], audit["rs1"]["step9"], audit["rs3"]["step7"]) == ("1", "1", "0")
    assert audit["rs5"]["reason"] == "low_or_invalid_info"
    assert manifest["exact_matches"] == {"step7": {"pigmentation": 2, "inflammation": 2},
                                         "step9": {"pigmentation": 1}}
    assert manifest["significant_rows"] == 2 and manifest["source_rows"] == 6
    assert json.loads((out / "source_manifest.json").read_text()) == manifest
    assert {r["SNP"] for r in rows} == set(audit)


# --------------------------------------------------------------------------- orchestration


def _panel_file(path, rows):
    _tsv(path, ("SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK"), rows)
    return path


@pytest.fixture
def panels(tmp_path, monkeypatch):
    step7 = _panel_file(tmp_path / "step7.tsv", [
        {"SNP": "rs1", "PRIMARY_DOMAIN": "pigmentation", "DOMAIN_RANK": "1"},
        {"SNP": "rs2", "PRIMARY_DOMAIN": "inflammation", "DOMAIN_RANK": "1"},
    ])
    step9 = _panel_file(tmp_path / "step9.tsv", [
        {"SNP": "rs1", "PRIMARY_DOMAIN": "pigmentation", "DOMAIN_RANK": "1"},
    ])
    monkeypatch.setattr(config, "STEP7_OUTPUT", step7)
    monkeypatch.setattr(config, "STEP9_OUTPUT", step9)

    def unexpected(*args, **kwargs):
        raise AssertionError("must not run")
    monkeypatch.setattr(perceived_age, "prepare_source", unexpected)
    return step7, step9


def test_run_checks_panels_before_writing(tmp_path, panels):
    step7, step9 = panels
    _panel_file(step9, [{"SNP": "rs1", "PRIMARY_DOMAIN": "inflammation", "DOMAIN_RANK": "1"}])
    with pytest.raises(ValueError, match="Step 9 is inconsistent"):
        perceived_age.run(tmp_path / "s", tmp_path / "c", tmp_path / "r", tmp_path / "out")
    _panel_file(step7, [{"SNP": "rs1", "PRIMARY_DOMAIN": "pigmentation", "DOMAIN_RANK": "1"}] * 2)
    with pytest.raises(ValueError, match="Duplicate SNP in step7"):
        perceived_age.run(tmp_path / "s", tmp_path / "c", tmp_path / "r", tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_run_refuses_existing_output(tmp_path, panels):
    (tmp_path / "out").mkdir()
    with pytest.raises(FileExistsError):
        perceived_age.run(tmp_path / "s", tmp_path / "c", tmp_path / "r", tmp_path / "out")


def test_run_freezes_step7_samples_for_step9(tmp_path, panels, monkeypatch):
    calls = []
    monkeypatch.setattr(perceived_age, "prepare_source", lambda *args: ("rows", "pool", "manifest"))
    monkeypatch.setattr(perceived_age, "run_panel",
                        lambda panel, candidates, rows, root, reference, frozen: calls.append(
                            (panel, candidates, frozen)))
    monkeypatch.setattr(comparison, "compare", lambda *args: calls.append(("compare", *args[2:])))
    output = tmp_path / "out"
    perceived_age.run(tmp_path / "s", tmp_path / "c", tmp_path / "r", output)
    step7, step9 = panels
    assert calls == [
        ("step7", step7, None),
        ("step9", step9, output.resolve() / "step7/11_eligibility/reference_samples.tsv"),
        ("compare", "rows", "pool", "manifest"),
    ]


@pytest.mark.parametrize("frozen", [False, True])
def test_run_panel_writes_grch38_overrides(tmp_path, monkeypatch, frozen):
    def effects(candidates, *args):
        folder = args[-2]
        folder.mkdir()
        _tsv(folder / "verified_effects.tsv", ("analysis_id", "SNP", "scientific_key"), [
            {"analysis_id": "haworth_32339537", "SNP": "rs7", "scientific_key": "k7"},
            {"analysis_id": "haworth_32339537", "SNP": "rs2", "scientific_key": "k2"},
        ])
    steps = []
    monkeypatch.setattr(perceived_age, "run_gwas_effects", effects)
    monkeypatch.setattr(perceived_age, "run_score_eligibility", lambda *a: steps.append("11"))
    monkeypatch.setattr(perceived_age, "run_paired_scores",
                        lambda eligibility, raw, evidence: steps.append(("12", evidence[1])))
    monkeypatch.setattr(perceived_age, "run_score_standardization", lambda *a: steps.append("13"))
    rows = [
        dict(SNP="rs7", reason="", chromosome="3", position=400, strand="-", effect_allele="T",
             other_allele="G", variant_key="GRCh38:3:400:T:G", source_row=2),
        dict(SNP="rs2", reason="reference_allele_mismatch"),
    ]
    samples = tmp_path / "frozen.tsv" if frozen else None
    perceived_age.run_panel("step7", tmp_path / "step7.tsv", rows, tmp_path, tmp_path / "ref", samples)
    remap = read_tsv(tmp_path / "step7" / "remap.tsv")
    assert len(remap) == 1
    assert {k: remap[0][k] for k in ("SNP", "chromosome", "position", "effect_allele", "other_allele")} == {
        "SNP": "rs7", "chromosome": "3", "position": "400", "effect_allele": "T", "other_allele": "G"}
    assert "strand -" in remap[0]["verification_evidence"]
    settings = json.loads((tmp_path / "step7" / "eligibility.json").read_text())
    assert settings["harmonisation"] == "remap.tsv" and settings["ld_r2"] == 0.2
    if frozen:
        assert settings["reference_samples"] == settings["scoring_samples"] == str(samples)
        assert settings["sample_call_rate"] == 0.0
    else:
        assert "reference_samples" not in settings and settings["sample_call_rate"] == 0.95
    assert steps == ["11", ("12", config.STEP2_OUTPUT), "13"]


# --------------------------------------------------------------------------- comparison

IDS = [("0", f"S{i}") for i in range(6)]


def dosage_table(columns):
    return {key: {snp: values[i] for snp, values in columns.items()} for i, key in enumerate(IDS)}


def test_raw_scores_count_the_effect_allele_and_impute_missing():
    weights = [
        dict(SNP="a", ref="G", counted_allele="G", weighted_weight="0.5", frequency=0.4),
        dict(SNP="b", ref="C", counted_allele="T", weighted_weight="-1.0", frequency=0.3),
    ]
    dosage = {("0", "P1"): {"a": 2.0, "b": 0.0}, ("0", "P2"): {"a": None, "b": 2.0}}
    scores = comparison.raw_scores(weights, dosage, [("0", "P1"), ("0", "P2")])
    # Dosages count REF; b counts the ALT allele, so 0 REF copies are 2 effect alleles.
    assert scores.tolist() == pytest.approx([2 * 0.5 + 2 * -1.0, 2 * 0.4 * 0.5 + 0 * -1.0])
    assert np.isnan(comparison.raw_scores([], dosage, [("0", "P1")])).all()


def test_standardize():
    z = comparison.standardize(np.array([1.0, 2.0, 3.0, 4.0]))
    assert z.mean() == pytest.approx(0) and pstdev(z) == pytest.approx(1)
    assert np.isnan(comparison.standardize(np.array([2.0, 2.0]))).all()
    assert np.isnan(comparison.standardize(np.array([1.0, np.nan]))).all()


def lead(snp, p, reason="", beta="0.1", effect="A"):
    return dict(SNP=snp, significant="1" if p < 5e-8 else "0", reason=reason, source_row=1,
                P_BOLT_LMM_INF=str(p), LOG_OR=beta, effect_allele=effect)


def test_benchmark_weights_clump_by_discovery_p():
    pool = {"s1": Locus("1", 1_000, "G", "A"), "s2": Locus("1", 2_000, "G", "A"),
            "s3": Locus("1", 900_000, "C", "A"), "s5": Locus("1", 5_000_000, "G", "A")}
    dosage = dosage_table({"s1": [0, 1, 2, 0, 1, 2], "s2": [0, 1, 2, 0, 1, 2], "s3": [2, 1, 0, 1, 1, 2],
                           "s5": [0, 1, 2, 1, 1, 0]})
    rows = [lead("s1", 1e-9), lead("s2", 1e-12), lead("s3", 1e-8, effect="A"),
            lead("s4", 1e-20, reason="low_or_invalid_info"), lead("s5", 0.3)]
    weights, audit = comparison.benchmark_weights(rows, pool, dosage, IDS)
    assert [w["SNP"] for w in weights] == ["s2", "s3"]
    by_id = {r["SNP"]: r for r in audit}
    assert set(by_id) == {"s1", "s2", "s3", "s4"}  # only genome-wide significant leads
    assert by_id["s1"]["reason"] == "ld_clumped" and by_id["s1"]["ld_index_snp"] == "s2"
    assert by_id["s4"]["reason"] == "low_or_invalid_info" and by_id["s4"]["qc_pass"] == 0
    # The effect allele A is ALT at s3, so its frequency is 1 minus the REF frequency (7/12).
    assert by_id["s3"]["frequency"] == pytest.approx(5 / 12)
    assert by_id["s2"]["frequency"] == pytest.approx(6 / 12)


def test_overlap_classifies_direct_proxy_and_unevaluable_matches():
    pool = {
        "L1": Locus("1", 5_000_000, "G", "A"), "L2": Locus("1", 1_000, "G", "A"),
        "L3": Locus("1", 600_000, "G", "A"), "L4": Locus("1", 2_000_000, "G", "A"),
        "L5": Locus("2", 1_000, "G", "A"), "M1": Locus("1", 1_500, "G", "A"),
        "M2": Locus("1", 600_500, "G", "A"), "M3": Locus("1", 2_000_100, "G", "A"),
    }
    pattern = [0, 1, 2, 0, 1, 2]
    dosage = dosage_table({"L1": pattern, "L2": pattern, "L3": pattern, "L4": pattern, "L5": pattern,
                           "M1": pattern, "M2": [1, 1, 1, 1, 0, 2], "M3": [2] * 6})
    weights = [{"SNP": snp} for snp in ("L1", "L2", "L3", "L4", "L5")]
    removed = comparison.overlap(weights, {"L1", "M1", "M2", "M3"}, pool, dosage, IDS)
    assert set(removed) == {"L1", "L2", "L4"}  # L3 has r2 = 0.125 < 0.2; L5 is on another chromosome
    assert removed["L1"] == dict(reason="direct", domain_snp="L1", r2=1, distance_bp=0)
    assert removed["L2"]["reason"] == "proxy" and removed["L2"]["r2"] == pytest.approx(1)
    assert removed["L2"]["distance_bp"] == 500
    assert removed["L4"] == dict(reason="ld_unevaluable", domain_snp="M3", r2=None, distance_bp=100)


def test_comparison_stats(monkeypatch):
    monkeypatch.setattr(comparison, "REPS", 1000)
    rng = np.random.default_rng(1)
    benchmark = rng.normal(size=40)
    weighted = benchmark + rng.normal(size=40)
    scores = {"weighted": weighted, "equal": np.ones(40), "biological": weighted * 1.1 + 0.01}
    rows = comparison.comparison_stats(scores, benchmark, dict(domain_snps=3, benchmark_snps=5))
    by_method = {r["method"]: r for r in rows}
    assert [r["method"] for r in rows] == list(comparison.METHODS)
    assert by_method["equal"]["status"] == "constant_or_unavailable_score" and "rho" not in by_method["equal"]
    w, b = by_method["weighted"], by_method["biological"]
    assert w["status"] == b["status"] == "defined"
    assert w["rho"] == pytest.approx(comparison.spearman(weighted, benchmark))
    assert w["rho_ci_low"] < w["rho"] < w["rho_ci_high"]
    assert w["bootstrap_low"] < w["rho"] < w["bootstrap_high"] and w["valid_draws"] == 1000
    assert "delta_vs_weighted" not in w
    # A positive affine transform has identical ranks, so the paired difference is exactly zero.
    assert b["delta_vs_weighted"] == 0 and b["delta_low"] == b["delta_high"] == 0

    empty = comparison.comparison_stats({}, benchmark, dict(domain_snps=0, benchmark_snps=5))
    assert {r["status"] for r in empty} == {"empty_domain"}
    flat = comparison.comparison_stats(scores, np.zeros(40), dict(domain_snps=3, benchmark_snps=5))
    assert {r["status"] for r in flat} == {"constant_or_unavailable_score"}


def _write_agreement(folder, rows):
    persons = []
    rng = np.random.default_rng(2)
    values = {m: rng.normal(size=10) for m in (*comparison.METHODS, "benchmark")}
    for i in range(10):
        persons.append(dict(panel="step7", domain="pigmentation", benchmark="full", FID="0", IID=f"S{i}",
                            benchmark_z=values["benchmark"][i],
                            **{m + "_z": values[m][i] for m in comparison.METHODS}))
    _tsv(folder / "individual_scores.tsv", tuple(persons[0]), persons)
    agreement = [dict(panel="step7", domain="pigmentation", benchmark="full", method=m, status="defined",
                      sample_count=10, rho=comparison.spearman(values[m], values["benchmark"]))
                 for m in comparison.METHODS]
    for row, change in zip(agreement, rows):
        row.update(change)
    _tsv(folder / "agreement.tsv", tuple(agreement[0]), agreement)


def test_verify_agreement_reproduces_saved_scores(tmp_path):
    _write_agreement(tmp_path, [])
    comparison.verify_agreement(tmp_path)
    _write_agreement(tmp_path, [{"rho": 0.99}])
    with pytest.raises(ValueError, match="do not reproduce"):
        comparison.verify_agreement(tmp_path)
    _write_agreement(tmp_path, [{"sample_count": 11}])
    with pytest.raises(ValueError, match="do not reproduce"):
        comparison.verify_agreement(tmp_path)


def test_write_summary_lists_pigmentation_first_and_marks_undefined(tmp_path, monkeypatch):
    monkeypatch.setattr(comparison, "REPS", 1000)
    rng = np.random.default_rng(3)
    benchmark = rng.normal(size=30)
    scores = {m: benchmark + rng.normal(size=30) for m in comparison.METHODS}
    rows = []
    for domain, snps, domain_scores in (("inflammation", 0, {}), ("pigmentation", 4, scores)):
        for label in ("full", "overlap_removed"):
            base = dict(panel="step7", domain=domain, benchmark=label, domain_snps=snps, benchmark_snps=7)
            rows.extend(comparison.comparison_stats(domain_scores, benchmark, base))
    comparison.write_summary(tmp_path, rows, leads=7, samples=30)
    text = (tmp_path / "summary.md").read_text()
    table = [line for line in text.splitlines() if line.startswith("| ") and "ρ" not in line]
    assert table[0].startswith("| pigmentation | 4 | ")
    assert table[1] == "| inflammation | 0 | — | — | — | — (—, —) | — |"
    weighted = next(r for r in rows if r["domain"] == "pigmentation" and r["method"] == "weighted"
                    and r["benchmark"] == "full")
    assert f"{weighted['rho']:.4f}" in table[0]
    assert "7 leads" in text and "30 EUR reference people" in text
    assert not math.isnan(weighted["rho"])
