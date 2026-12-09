import gzip
import hashlib
import json
from functools import partial
from pathlib import Path

import pytest

from pipeline.gwas_effects import run_gwas_effects
from pipeline.paired_scores import _check_plink, run_paired_scores
from pipeline.pgs001897_benchmark import (
    _agreement_row,
    _calculate_position_batches,
    _read_published,
    run_benchmark,
    run_pgs001897_benchmark,
    write_benchmark_summary,
)
from pipeline.score_eligibility import run_score_eligibility
from pipeline.score_standardization import run_score_standardization
from run_pipeline import _validate_range
from tests.test_score_eligibility import make_effects, make_reference, read_tsv, write_tsv


@pytest.mark.parametrize(("score_id", "weight_type"), [
    ("PGS004336", "beta"), ("PGS000260", "NR"), ("PGS004335", "beta"), ("PGS000252", "NR"),
])
def test_benchmark_reads_catalog_inferred_alleles(score_id, weight_type):
    file = gzip.compress((
        f"#pgs_id={score_id}\n#HmPOS_build=GRCh38\n#weight_type={weight_type}\n#variants_number=2\n"
        "rsID\thm_rsID\thm_chr\thm_pos\teffect_allele\teffect_weight\thm_source\thm_inferOtherAllele\n"
        "rs1\trs1\t1\t100\tG\t2\tENSEMBL\tA\n"
        "rs2\trs2\t1\t200\tG\t-1\tliftover\tA\n"
    ).encode())
    assert [row["other_allele"] for row in _read_published(file, score_id)] == ["A", ""]
    with pytest.raises(ValueError, match="GRCh38"):
        list(_read_published(gzip.compress(gzip.decompress(file).replace(b"GRCh38", b"GRCh37")), score_id))


def test_ibd_position_batches_use_unique_allele_pairs(tmp_path):
    prefix = make_reference(tmp_path)
    file = gzip.compress(
        b"#pgs_id=PGS000017\n#HmPOS_build=GRCh38\n#weight_type=NR\n#variants_number=7\n"
        b"hm_rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n"
        b"\t1\t100\tG\tA\t2\n"
        b"\t1\t4000\tT\tC\t-1\n"
        b"\t1\t5000\tA\tT\t3\n"
        b"\t1\t8000\tA\tG\t4\n"
        b"\t1\t9000\tA\tG\t5\n"
        b"\t1\t9900\tA\tG\t6\n"
        b"\t\t\tA\tG\t7\n"
    )
    selected = {("f", "A"), ("f", "B"), ("g", "C"), ("f", "D"), ("h", "E")}
    files = {ext: (prefix.with_suffix(f".{ext}"), None) for ext in ("pvar", "pgen", "psam")}
    digest = hashlib.sha256(files["pvar"][0].read_bytes()).hexdigest()
    stage = tmp_path / "result"
    stage.mkdir()
    executable, _ = _check_plink()
    scores, used, total, excluded = _calculate_position_batches(
        tmp_path, stage, _read_published(file, "PGS000017"), executable, files,
        selected, selected - {("h", "E")}, [], "PGS000017", digest,
    )
    assert (used, total) == (2, 7)
    assert excluded == {
        "unresolved_palindromic_strand": 1, "ambiguous_reference_match": 1,
        "duplicate_or_missing_reference_id": 1, "missing_reference_variant": 1,
        "missing_harmonised_position": 1,
    }
    assert {iid: score for (_, iid), score in scores.items()} == pytest.approx({
        "A": 4, "B": 1, "C": -2, "D": 2.25, "E": -2,
    })
    with gzip.open(stage / "variant_audit_1.tsv.gz", "rt") as audit:
        assert "position_strand_complement" in audit.read()


def test_three_benchmark_rankings_with_ties():
    published = [1, 2, 2, 4]
    assert _agreement_row("equal", [0, 1, 2, 2], published)["spearman_rho"] == pytest.approx(5 / 6)
    assert _agreement_row("weighted", [0, 1, 1, 2], published)["spearman_rho"] == pytest.approx(1)
    assert _agreement_row("biological", [0, 1, 3, 2], published)["spearman_rho"] == pytest.approx(
        3 / (4.5 * 5) ** 0.5
    )


@pytest.mark.parametrize(("score_id", "empty_matrix"), [
    ("PGS020001", False), ("PGS020001", True), ("PGS002143", False),
])
def test_domain_benchmark_reuses_published_scores_and_tracks_direction(tmp_path, score_id, empty_matrix):
    reference = make_reference(tmp_path)
    candidates = make_effects(tmp_path, betas={"rs4": "0"} if empty_matrix else None, evidence=lambda snp: {
        "GENE(S)": "GENE", "EQTL_SCORE": "0", "EQTL_SOURCE_STATUS": "missing files: skin",
        "PQTL_SCORE": "0", "PQTL_SOURCE_STATUS": "scanned available files: file",
        "SKIN_EXPRESSION_SCORE": "1",
    })
    is_grip = score_id == "PGS002143"
    rows = read_tsv(candidates)
    for row in rows:
        row["PRIMARY_DOMAIN"] = "mitochondrial_function" if is_grip else (
            "extracellular_matrix" if row["SNP"] == "rs4" else "genomic_stability"
        )
    write_tsv(candidates, tuple(rows[0]), rows)
    settings_path = tmp_path / "A.json"
    settings = json.loads(settings_path.read_text())
    settings.update(
        phenotype="Hand grip strength (mean of both)" if is_grip else "Actinic keratosis",
        higher_phenotype_means="stronger grip" if is_grip else "higher actinic keratosis susceptibility",
    )
    settings_path.write_text(json.dumps(settings))
    effects = tmp_path / "effects"
    run_gwas_effects(candidates, tmp_path / "ledger.tsv", tmp_path / "catalog.tsv",
                     tmp_path / "unused.tsv", effects, settings_path)
    (tmp_path / "I.tsv").write_text("FID\tIID\nf\tA\nf\tB\ng\tC\nf\tD\nh\tE\n")
    (tmp_path / "R.tsv").write_text("FID\tIID\nf\tA\nf\tB\ng\tC\nf\tD\n")
    options = tmp_path / "elig.json"
    options.write_text(json.dumps({
        "reference_prefix": reference.name, "scoring_samples": "I.tsv", "reference_samples": "R.tsv",
        "sample_call_rate": 0.5,
        "variant_call_rate": 0.5, "ld_window_kb": 0.5,
    }))
    expression = tmp_path / "expression.tsv"
    expression.write_text("GENE\tSKIN_EXPRESSION_SCORE\nGENE\t1\n")
    eligibility, raw, standardized = (tmp_path / name for name in ("eligibility", "raw", "standardized"))
    run_score_eligibility(candidates, [effects], eligibility, options)
    run_paired_scores(eligibility, raw, (candidates, expression))
    run_score_standardization(raw, standardized)

    weights = tmp_path / "published.txt.gz"
    with gzip.open(weights, "wt") as handle:
        handle.write(
            f"#pgs_id={score_id}\n#HmPOS_build=GRCh38\n#weight_type=beta\n#variants_number=2\n"
            "hm_rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n"
            "\t1\t100\tG\tA\t2\n"
            "rs6\t1\t4000\tT\tC\t-1\n"
        )
    output = tmp_path / "trait" / "benchmarks" / score_id
    result = run_benchmark(standardized, output, score_id, weights)
    assert result["used_variant_count"] == 2
    scores = {row["IID"]: row for row in read_tsv(output / "individual_scores.tsv")}
    raw_column = f"{score_id.lower()}_raw"
    assert float(scores["A"][raw_column]) == 4
    assert float(scores["D"][raw_column]) == pytest.approx(2.25)
    assert len(list(output.glob("variant_audit_1.*"))) == 1
    summary = read_tsv(write_benchmark_summary(tmp_path))
    if is_grip:
        assert len(summary) == 3
        assert {row["primary_domain"] for row in summary} == {"mitochondrial_function"}
        assert all(
            float(row[f"{score_id.lower()}_weaker_grip"]) == -float(row[raw_column])
            for row in scores.values()
        )
        for row in read_tsv(standardized / "individual_scores.tsv"):
            assert float(scores[row["IID"]]["weighted_weaker_grip_z"]) == -float(row["weighted_z"])
    else:
        assert len(summary) == 6
        ecm = [row for row in summary if row["primary_domain"] == "extracellular_matrix"]
        assert {row["method"] for row in ecm} == {"weighted", "equal", "biological"}
        assert {row["retained_snps"] for row in ecm} == {"0" if empty_matrix else "1"}
        assert {row["status"] for row in ecm} == {"skipped_empty" if empty_matrix else "defined"}
        values = {row["spearman_rho"] for row in ecm}
        if empty_matrix:
            assert values == {""}
        else:
            assert len(values) == 1 and "" not in values


def test_evidence_gap_summary_leaves_correlations_blank(tmp_path):
    folder = tmp_path / "hand_grip_strength"
    folder.mkdir()
    (folder / "manifest.json").write_text(json.dumps({
        "status": "benchmark_evidence_gap", "score_id": "PGS002143", "published_variant_count": 966283,
        "reason": "Missing signed GWAS effects for mean grip strength.",
    }))
    rows = read_tsv(write_benchmark_summary(tmp_path))
    assert {row["method"] for row in rows} == {"equal", "weighted", "biological"}
    assert {row["status"] for row in rows} == {"evidence_gap"}
    assert all(row["primary_domain"] == "mitochondrial_function" and not row["spearman_rho"] for row in rows)


@pytest.mark.parametrize(("score_id", "phenotype", "direction", "sample_size", "label"), [
    ("PGS001897", "Skin color", "lighter skin", "4,985", "darker"),
    ("PGS001937", "Ease of skin tanning", "tans more readily", "4,973", "less_tanning"),
])
def test_benchmark_uses_frozen_samples_and_its_own_variants(
    tmp_path, score_id, phenotype, direction, sample_size, label,
):
    reference = make_reference(tmp_path)
    candidates = make_effects(tmp_path)
    settings = json.loads((tmp_path / "A.json").read_text())
    settings.update(phenotype=phenotype, higher_phenotype_means=direction, catalog_match={
        "DISEASE/TRAIT": phenotype, "PUBMEDID": "36672889",
        "INITIAL SAMPLE SIZE": f"{sample_size} Iberian ancestry individuals", "STUDY": "Synthetic study",
    })
    study = tmp_path / "study.json"
    study.write_text(json.dumps(settings))
    effects = tmp_path / "effects"
    run_gwas_effects(candidates, tmp_path / "ledger.tsv", tmp_path / "catalog.tsv",
                     tmp_path / "unused.tsv", effects, study)
    (tmp_path / "I.tsv").write_text("FID\tIID\nf\tA\nf\tB\ng\tC\nf\tD\nh\tE\n")
    (tmp_path / "R.tsv").write_text("FID\tIID\nf\tA\nf\tB\ng\tC\nf\tD\n")
    options = tmp_path / "elig.json"
    options.write_text(json.dumps({
        "reference_prefix": reference.name, "scoring_samples": "I.tsv", "reference_samples": "R.tsv",
        "sample_call_rate": 0, "variant_call_rate": 0.5, "ld_window_kb": 0.5,
    }))
    eligibility, raw, standardized = (tmp_path / name for name in ("eligibility", "raw", "standardized"))
    run_score_eligibility(candidates, [effects], eligibility, options)
    run_paired_scores(eligibility, raw)
    run_score_standardization(raw, standardized)

    # rs1 is absent from the GCAT source fixture. rs6 is missing in D.
    assert "rs1" not in {row["SNP"] for row in read_tsv(eligibility / "eligible_variants.tsv")}
    weights = tmp_path / "published.txt.gz"
    with gzip.open(weights, "wt") as handle:
        handle.write(
            f"#pgs_id={score_id}\n#HmPOS_build=GRCh38\n#weight_type=beta\n#variants_number=6\n"
            "rsID\thm_rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n"
            "rs1\trs1\t1\t100\tG\tA\t2\n"
            "rs6\trs6\t1\t4000\tT\tC\t-1\n"
            "rs7\trs7\t1\t5000\tA\tT\t3\n"
            "rs10\trs10\t1\t8000\tA\tG\t4\n"
            "rs11\trs11\t1\t9000\tA\tG\t5\n"
            "rs99\trs99\t1\t9900\tA\tG\t6\n"
        )
    originals = {
        path: path.read_bytes()
        for directory in (effects, eligibility, raw, standardized)
        for path in directory.rglob("*") if path.is_file()
    }
    legacy = score_id == "PGS001897"
    output = tmp_path / (
        "skin_colour_pgs001897/pgs001897" if legacy else f"ease_of_tanning/benchmarks/{score_id}"
    )
    benchmark = run_pgs001897_benchmark if legacy else partial(run_benchmark, score_id=score_id)
    result = benchmark(standardized, output, score_file=weights)
    assert result["used_variant_count"] == 2
    assert result["reference_count"] == 4
    assert result["exclusion_counts"] == {
        "unresolved_palindromic_strand": 1, "duplicate_reference_identity": 1,
        "duplicate_reference_id": 1, "missing_reference_variant": 1,
    }
    assert all(path.read_bytes() == content for path, content in originals.items())

    rows = {r["IID"]: r for r in read_tsv(output / "individual_scores.tsv")}
    # Score sums are 2 times REF copies at rs1 minus ALT copies at rs6.
    assert {iid: float(r[f"{score_id.lower()}_raw"]) for iid, r in rows.items()} == pytest.approx({
        "A": 4, "B": 1, "C": -2, "D": 2.25, "E": -2,
    })
    for r in read_tsv(standardized / "individual_scores.tsv"):
        if r["primary_domain"] == "pigmentation":
            assert float(rows[r["IID"]][f"weighted_{label}_z"]) == -float(r["weighted_z"])
            assert float(rows[r["IID"]][f"equal_{label}_z"]) == -float(r["equal_z"])
    expected_files = {"individual_scores.tsv", "variant_audit.tsv", "manifest.json"}
    if legacy:
        expected_files.add("agreement.tsv")
    assert {p.name for p in output.iterdir()} == expected_files
    summary = read_tsv(write_benchmark_summary(tmp_path))
    assert all(r["trait"] == phenotype and r["published_pgs"] == score_id for r in summary)
    comparisons = {r["method"]: r for r in summary}
    assert set(comparisons) == {"weighted", "equal"}
    # Average ranks for B and D tie only in the GCAT scores, and C and E tie in both.
    assert all(r["sample_count"] == "5" and float(r["spearman_rho"]) == pytest.approx((9 / 9.5) ** 0.5)
               for r in comparisons.values())

    with pytest.raises(FileExistsError):
        benchmark(standardized, output, score_file=weights)
    with pytest.raises(ValueError, match="separate"):
        benchmark(standardized, standardized / "benchmark", score_file=weights)
    scores = standardized / "individual_scores.tsv"
    scores.write_bytes(scores.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="fingerprint"):
        benchmark(standardized, tmp_path / "tampered", score_file=weights)


@pytest.mark.parametrize("option", ["pgs001897_output", "pgs001937_output"])
def test_runner_rejects_benchmark_without_step_13(option):
    with pytest.raises(ValueError, match="requires Step 13"):
        _validate_range(1, 9, None, None, None, None, None, None, **{option: Path("benchmark")})
