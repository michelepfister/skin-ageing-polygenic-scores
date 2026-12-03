import gzip
import json
from functools import partial
from pathlib import Path

import pytest

from pipeline.gwas_effects import run_gwas_effects
from pipeline.paired_scores import run_paired_scores
from pipeline.pgs001897_benchmark import run_benchmark, run_pgs001897_benchmark, write_benchmark_summary
from pipeline.score_eligibility import run_score_eligibility
from pipeline.score_standardization import run_score_standardization
from run_pipeline import _validate_range
from tests.test_score_eligibility import make_effects, make_reference, read_tsv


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
