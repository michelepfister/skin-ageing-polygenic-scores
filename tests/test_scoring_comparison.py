"""Tests for the strongest-SNP baseline and the regional overlap scripts."""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def _load(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sc = _load("scoring_comparison")
ro = _load("regional_overlap")


# --------------------------------------------------------------------------- SNP order

def _variants(pvalues, keys=None):
    keys = keys or [f"GRCh38:1:{100 + i}:A:G" for i in range(len(pvalues))]
    return pd.DataFrame({"SNP": [f"rs{i}" for i in range(len(pvalues))], "variant_key": keys,
                         "discovery_pvalue": pvalues})


def test_order_uses_exact_pvalues_beyond_float_range():
    ordered = sc.order_by_pvalue(_variants(["3E-8", "21E-1360", "1E-1400", "0.5"]), "t")
    assert list(ordered["SNP"]) == ["rs2", "rs1", "rs0", "rs3"]


def test_order_breaks_ties_by_variant_key():
    keys = ["GRCh38:2:5:A:G", "GRCh38:1:9:A:G", "GRCh38:1:10:A:G"]
    ordered = sc.order_by_pvalue(_variants(["1E-8", "1E-8", "0.01"], keys), "t")
    assert list(ordered["SNP"]) == ["rs1", "rs0", "rs2"]


@pytest.mark.parametrize("value", ["abc", "-1E-5", "2", "NaN"])
def test_order_rejects_invalid_pvalues(value):
    with pytest.raises(ValueError, match="invalid discovery p-value"):
        sc.order_by_pvalue(_variants([value]), "t")


def test_order_rejects_duplicate_variant_keys():
    with pytest.raises(ValueError, match="duplicate variant keys"):
        sc.order_by_pvalue(_variants(["0.1", "0.2"], ["GRCh38:1:1:A:G"] * 2), "t")


# --------------------------------------------------------------------------- dosage recovery

LOCI = {
    "rs0": {"weighted_weight": 0.2, "equal_weight": 1.0, "gbar": 0.8, "imputation_dosage": 0.8},
    "rs1": {"weighted_weight": -0.1, "equal_weight": -1.0, "gbar": 1.1, "imputation_dosage": 1.1},
}
PARAMETERS = {"weighted": {"sd": 0.3}, "equal": {"sd": 1.4}}
DOSAGES = {"rs0": [0.0, 1.0, 2.0, 0.8], "rs1": [2.0, 1.1, 0.0, 1.0]}


def _contributions(dosages=DOSAGES):
    rows = []
    for snp, values in dosages.items():
        locus = LOCI[snp]
        c = locus["weighted_weight"] / 0.3 - locus["equal_weight"] / 1.4
        for person, value in enumerate(values):
            rows.append({"FID": "0", "IID": f"P{person}", "SNP": snp,
                         "delta_z_contribution": c * (value - locus["gbar"])})
    return pd.DataFrame(rows)


def test_recover_dosages_round_trips_genotypes_and_imputation():
    recovered = sc.recover_dosages(_contributions(), LOCI, PARAMETERS, "t")
    for snp, values in DOSAGES.items():
        assert recovered[snp].tolist() == values


def test_recover_dosages_rejects_non_genotype_values():
    with pytest.raises(ValueError, match="not genotypes"):
        sc.recover_dosages(_contributions({**DOSAGES, "rs0": [0.0, 1.5, 2.0, 0.8]}), LOCI, PARAMETERS, "t")


def test_recover_dosages_rejects_unidentifiable_coefficient():
    loci = {**LOCI, "rs0": {**LOCI["rs0"], "weighted_weight": 0.3 / 1.4}}
    with pytest.raises(ValueError, match="does not identify"):
        sc.recover_dosages(_contributions(), loci, PARAMETERS, "t")


def test_recover_dosages_requires_every_person_and_snp():
    with pytest.raises(ValueError, match="do not cover"):
        sc.recover_dosages(_contributions().iloc[1:], LOCI, PARAMETERS, "t")


# --------------------------------------------------------------------------- prefix scores

def test_prefix_scores_keep_exact_ties():
    ordered = pd.DataFrame({"SNP": ["a", "b", "c"]})
    loci = {"a": {"weighted_weight": 0.1}, "b": {"weighted_weight": 0.2}, "c": {"weighted_weight": 0.3}}
    # 0.1 + 0.2 and 0.3 differ by ~5e-17 in floating point; both people must stay tied.
    dosages = pd.DataFrame({"a": [1.0, 0.0], "b": [1.0, 0.0], "c": [0.0, 1.0]})
    scores = sc.prefix_scores(ordered, loci, dosages, [1, 3])
    assert scores[1].tolist() == [0.1, 0.0]
    assert scores[3][0] == scores[3][1]


@pytest.mark.parametrize(("n", "expected"), [(1, [1]), (2, [1, 2]), (8, [1, 2, 3, 5, 8]),
                                             (40, [1, 2, 3, 5, 10, 20, 30, 40])])
def test_k_values_end_with_the_full_panel(n, expected):
    assert sc._ks(n) == expected


def test_rho_flags_constant_scores():
    rho, status = sc._rho(np.ones(5), np.arange(5.0))
    assert np.isnan(rho) and status == "constant_score"


def test_orientation_requires_the_benchmark_score():
    full = np.array([0.1, 0.4, -0.2, 0.3])
    assert sc._orientation(full, -2 * full + 1, "t") == -1
    with pytest.raises(ValueError, match="does not reproduce"):
        sc._orientation(full, np.array([0.1, -0.4, 0.2, 0.3]), "t")


# --------------------------------------------------------------------------- regional windows

def test_windows_merge_overlaps_per_chromosome():
    variants = pd.DataFrame({"chromosome": ["1", "1", "chr1", "2"],
                             "position": ["1000", "1500", "5000", "300"]})
    windows = ro.build_windows(variants, 600)
    assert windows == {"1": [(400, 2100), (4400, 5600)], "2": [(1, 900)]}


@pytest.mark.parametrize(("chrom", "position", "inside"), [
    ("1", "400", True), ("1", "2100", True), ("1", "2101", False), ("1", "399", False),
    ("chr1", "5000", True), ("2", "1", True), ("3", "300", False), ("1", "", False),
])
def test_in_windows_edges(chrom, position, inside):
    windows = {"1": [(400, 2100), (4400, 5600)], "2": [(1, 900)]}
    assert ro.in_windows(chrom, position, windows) is inside


def test_filter_score_file_keeps_header_and_updates_count(tmp_path):
    source = tmp_path / "score.txt.gz"
    header = "#pgs_id=PGS000001\n#variants_number=3\n#HmPOS_build=GRCh38\n"
    table = ("rsID\teffect_allele\teffect_weight\thm_chr\thm_pos\n"
             "rs1\tA\t0.1\t1\t1000\nrs2\tA\t0.2\t1\t9000\nrs3\tG\t0.3\t2\t500\n")
    with gzip.open(source, "wt") as handle:
        handle.write(header + table)
    kept = ro.filter_score_file(source, tmp_path / "out.txt.gz", {"1": [(500, 1500)], "2": [(1, 600)]})
    assert kept == 2
    text = gzip.open(tmp_path / "out.txt.gz", "rt").read()
    assert text.startswith("#pgs_id=PGS000001\n#variants_number=2\n#HmPOS_build=GRCh38\nrsID\t")
    assert "rs1\t" in text and "rs3\t" in text and "rs2\t" not in text


def test_used_audit_reads_every_chromosome_file(tmp_path):
    for chrom, reasons in (("1", ["used", "missing"]), ("2", ["used"])):
        pd.DataFrame({"hm_chr": chrom, "hm_pos": ["10"] * len(reasons),
                      "variant_key": [f"k{chrom}{i}" for i in range(len(reasons))], "reason": reasons}
                     ).to_csv(tmp_path / f"variant_audit_{chrom}.tsv.gz", sep="\t", index=False)
    used = ro.used_audit(tmp_path, {}, tmp_path)
    assert sorted(used["variant_key"]) == ["k10", "k20"]


def test_used_audit_rejects_a_variant_used_twice(tmp_path):
    pd.DataFrame({"hm_chr": ["1", "1"], "hm_pos": ["10", "10"], "variant_key": ["k", "k"],
                  "reason": ["used", "used"]}).to_csv(tmp_path / "variant_audit.tsv", sep="\t", index=False)
    with pytest.raises(ValueError, match="more than once"):
        ro.used_audit(tmp_path)


def test_regional_variants_must_match_by_identity():
    ro.check_regional_variants({"a", "b"}, {"b", "a"}, "x")
    # Same count, different variants: a count check alone would pass this.
    with pytest.raises(ValueError, match="1 extra, 1 missing"):
        ro.check_regional_variants({"a", "b"}, {"a", "c"}, "x")


@pytest.mark.parametrize("text, expected", [
    ("21E-1360", "2.1e-1359"),            # beyond float range
    ("34258799999999999E-70", "3.4e-54"),
    ("48974498781471E-15", "0.049"),
    ("585289E-11", "5.9e-6"),
    ("995E-6", "1.0e-3"),
    ("0", "0"),
    ("9E-1", "0.9"),
])
def test_display_pvalue_rounds_the_exact_value(text, expected):
    assert sc.display_pvalue(sc._pvalue(text, "x")) == expected
