import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from pipeline.gwas_effects import CATALOG_COLUMNS, EFFECT_COLUMNS, run_gwas_effects
from pipeline.reference_samples import read_samples, requested_samples
from pipeline.score_eligibility import Locus, _harmonise, _ld_clump, _target, run_score_eligibility


def write_tsv(path, fields, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def make_reference(folder):
    plink = shutil.which("plink2")
    if not plink:
        pytest.skip("PLINK 2 is required for the synthetic dosage integration test")
    vcf = folder / "reference.vcf"
    prefix = folder / "reference"
    vcf.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Alternate allele dosage">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF\n'
    )
    correlated = "0/0:0\t0/1:1\t1/1:2\t./.:0.375\t1/1:2\t./.:."
    variants = [
        (100, "rs1", "G", "A", correlated), (200, "rs2", "G", "A", correlated),
        (300, "rs3", "A", "G", correlated), (2_000, "rs4", "G", "A", correlated),
        (3_000, "rs5", "G", "A", "0/0:0\t0/0:0\t0/0:0\t0/0:0\t1/1:2\t./.:."),
        (4_000, "rs6", "G", "A", "0/0:0\t0/1:1\t1/1:2\t./.:.\t1/1:2\t./.:."),
        (5_000, "rs7", "T", "A", correlated), (7_000, "rs9", "G", "AT", correlated),
        (8_000, "rs10", "G", "A", correlated), (8_000, "alias", "G", "A", correlated),
        (9_000, "rs11", "G", "A", correlated), (9_100, "rs11", "G", "A", correlated),
    ]
    with vcf.open("a") as file:
        for pos, snp, ref, alt, calls in variants:
            file.write(f"1\t{pos}\t{snp}\t{ref}\t{alt}\t.\tPASS\t.\tGT:DS\t{calls}\n")
    subprocess.run([plink, "--vcf", str(vcf), "dosage=DS", "--make-pgen", "--out", str(prefix)],
                   check=True, capture_output=True, text=True)
    prefix.with_suffix(".psam").write_text(
        "#FID\tIID\tPAT\tMAT\tSEX\tSuperPop\tPopulation\n"
        "f\tA\t0\t0\t1\tEUR\tGBR\n"
        "f\tB\t0\t0\t2\tEUR\tGBR\n"
        "g\tC\t0\t0\t1\tEUR\tGBR\n"
        "f\tD\tA\tB\t2\tEUR\tGBR\n"
        "h\tE\t0\t0\t1\tEUR\tGBR\n"
        "i\tF\t0\t0\t2\tEUR\tGBR\n"
    )
    return prefix


def make_effects(folder, betas=None, evidence=None):
    positions = [100, 200, 300, 2_000, 3_000, 4_000, 5_000, 6_000, 7_000, 8_000, 9_000]
    candidates = folder / "07_domain_normalized_ranked_snps.tsv"
    ledger = folder / "ledger.tsv"
    catalog = folder / "catalog.tsv"
    candidate_rows, ledger_rows, rows = [], [], []
    for index, position in enumerate(positions, 1):
        snp = f"rs{index}"
        candidate_rows.append({
            "SNP": snp, "PRIMARY_DOMAIN": "inflammation" if index == 3 else "pigmentation",
            "DOMAIN_RANK": index, "GWAS_ASSOCIATION_ID": f"ledger{index}",
            **(evidence(snp) if evidence else {}),
        })
        ledger_rows.append({
            "GWAS_ASSOCIATION_ID": f"ledger{index}", "SNPS": snp, "DISEASE/TRAIT": "Prioritisation trait",
        })
        ea, oa = {3: ("T", "C"), 4: ("G", "A"), 7: ("A", "T")}.get(index, ("A", "G"))
        rows.append({
            "rsid": snp, "chromosome": "1", "base_pair_location": position,
            "effect_allele": ea, "other_allele": oa, "p_value": "1e-450" if index == 2 else "1e-350",
            "beta": (betas or {}).get(snp, "-0.3" if index == 3 else "0.2"),
        })
    write_tsv(candidates, tuple(candidate_rows[0]), candidate_rows)
    write_tsv(ledger, ("GWAS_ASSOCIATION_ID", *CATALOG_COLUMNS), ledger_rows)
    write_tsv(catalog, CATALOG_COLUMNS, [
        {name: row.get(name, "") for name in CATALOG_COLUMNS} for row in ledger_rows
    ])
    for analysis, effects in (("A", rows[1:]), ("B", rows[:3]), ("C", [])):
        source = folder / f"{analysis}.tsv"
        write_tsv(source, (*EFFECT_COLUMNS, "beta"), effects)
        settings = {
            "analysis_id": analysis, "phenotype": f"Synthetic trait {analysis}", "build": "GRCh38",
            "higher_phenotype_means": "more of the trait", "ancestry": "European",
            "units": "score points", "model": "additive_per_allele", "effect_type": "signed_beta",
            "source_file": source.name, "source_url": "synthetic",
            "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "verification_evidence": "Synthetic test fixture",
        }
        settings_path = folder / f"{analysis}.json"
        settings_path.write_text(json.dumps(settings))
        run_gwas_effects(candidates, ledger, catalog, folder / "unused.tsv", folder / analysis, settings_path)
    return candidates


def test_step_11_runner_with_plink_dosages(tmp_path):
    reference = make_reference(tmp_path)
    candidates = make_effects(tmp_path)
    panel = tmp_path / "09_final_candidate_panel.tsv"
    panel.write_text("SNP\nrs1\n")
    (tmp_path / "I.tsv").write_text("FID\tIID\ni\tF\nh\tE\nf\tD\ng\tC\nf\tB\nf\tA\n")
    (tmp_path / "R.tsv").write_text("FID\tIID\nf\tD\ng\tC\nf\tA\nf\tB\n")
    settings = tmp_path / "step11.json"
    settings.write_text(json.dumps({
        "reference_prefix": reference.name, "scoring_samples": "I.tsv", "reference_samples": "R.tsv",
        "sample_call_rate": 0.8, "ld_window_kb": 0.5,
    }))
    out = tmp_path / "eligibility"
    originals = {path: path.read_bytes() for path in (candidates, panel, tmp_path / "A/verified_effects.tsv")}
    repo = Path(__file__).resolve().parents[1]
    command = [
        sys.executable, str(repo / "run_pipeline.py"), "--start-from", "11", "--stop-after", "11",
        "--eligibility-config", str(settings), "--eligibility-output", str(out),
    ]
    for analysis in ("B", "C", "A"):
        command.extend(["--effects-input", str(tmp_path / analysis)])
    process = subprocess.run(command, env={**os.environ, "GWAS_PIPELINE_RESULTS_DIR": str(tmp_path)},
                             capture_output=True, text=True)
    assert process.returncode == 0, process.stderr
    results = {(row["analysis_id"], row["SNP"]): row for row in read_tsv(out / "eligible_variants.tsv")}
    assert set(results) == {("A", "rs2"), ("A", "rs3"), ("A", "rs4"), ("B", "rs1"), ("B", "rs3")}
    assert results["A", "rs2"]["counted_allele"] == "A"  # ALT
    assert results["A", "rs4"]["counted_allele"] == "G"  # REF
    assert results["A", "rs3"]["harmonisation"] == "strand_complement"
    assert results["A", "rs3"]["counted_allele"] == "A"
    assert results["A", "rs3"]["equal_weight"] == "-1"
    assert float(results["A", "rs2"]["effect_allele_frequency_in_R"]) == (0 + 1 + 2 + 0.375) / 8
    assert float(results["A", "rs3"]["effect_allele_frequency_in_R"]) == 1 - (0 + 1 + 2 + 0.375) / 8
    assert results["A", "rs2"]["observed_alleles_in_R"] == "8"
    freqs = {row["ID"]: row for row in read_tsv(out / "reference_frequencies.afreq")}
    assert float(freqs["rs2"]["ALT_FREQS"]) == (0 + 1 + 2 + 0.375) / 8
    assert freqs["rs2"]["OBS_CT"] == "8"
    assert {row["IID"] for row in read_tsv(out / "reference_samples.tsv")} == {"A", "B", "C", "D"}
    assert {row["IID"] for row in read_tsv(out / "selected_samples.tsv")} == {"A", "B", "C", "D", "E"}
    audit = {(row["analysis_id"], row["SNP"]): row for row in read_tsv(out / "eligibility_audit.tsv")}
    assert len(audit) == 33
    assert audit["B", "rs2"]["ld_index_snp"] == "rs1"
    assert audit["B", "rs2"]["ld_joint_observed"] == "4"
    for snp, reason in (
        ("rs1", "no_verified_effect"), ("rs5", "no_dosage_variation_in_reference"),
        ("rs6", "low_variant_call_rate"), ("rs7", "unresolved_palindromic_strand"),
        ("rs8", "missing_reference_variant"), ("rs9", "unsupported_reference_alleles"),
        ("rs10", "duplicate_reference_identity"), ("rs11", "duplicate_reference_id"),
    ):
        assert audit["A", snp]["reason"] == reason
    assert {"D", "F"} <= {row["IID"] for row in read_tsv(out / "sample_qc_audit.tsv")}
    assert any(row["status"] == "above_threshold" and row["domain_a"] != row["domain_b"]
               for row in read_tsv(out / "residual_ld.tsv"))
    assert any(row["analysis_id"] == "C" and row["status"] == "empty"
               for row in read_tsv(out / "model_summary.tsv"))
    model_rows = [
        row for model in read_tsv(out / "model_summary.tsv") if model["model_file"]
        for row in read_tsv(out / model["model_file"])
    ]
    assert {(row["analysis_id"], row["SNP"]): row for row in model_rows} == results
    assert read_tsv(out / "shared_variants.tsv")[0]["shared_count"] == "1"
    assert {path: path.read_bytes() for path in originals} == originals
    assert not (out / "individual_scores.tsv").exists()
    with pytest.raises(FileExistsError):
        run_score_eligibility(candidates, [tmp_path / "A"], out, settings)
    assert run_score_eligibility(candidates, [tmp_path / "C"], tmp_path / "empty", settings)[
        "status"
    ] == "empty_qc_pool"

    # The production reference has an IID-only PSAM and uses founders by default.
    psam = reference.with_suffix(".psam")
    psam.write_text("".join(
        ("#" if i == 0 else "") + line.split("\t", 1)[1] + "\n"
        for i, line in enumerate(psam.read_text().splitlines())
    ))
    settings.write_text(json.dumps({"reference_prefix": reference.name, "sample_call_rate": 0.8}))
    out_founders = tmp_path / "founders"
    run_score_eligibility(candidates, [tmp_path / "A"], out_founders, settings)
    frozen = read_tsv(out_founders / "reference_samples.tsv")
    assert {(row["FID"], row["IID"]) for row in frozen} == {("0", iid) for iid in "ABCE"}
    assert read_tsv(out_founders / "selected_samples.tsv") == frozen

    candidates.write_bytes(candidates.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="different Step 7 snapshot"):
        run_score_eligibility(candidates, [tmp_path / "A"], tmp_path / "stale", settings)
    assert not (tmp_path / "stale").exists()


@pytest.mark.parametrize("scoring,reference,error", [
    (b"IID\nA\n", b"IID\nB\n", "nonempty subset"),
    (None, b"IID\nZ\n", "unknown"),
    (None, b"IID\nA\nA\n", "duplicate"),
])
def test_reference_membership(scoring, reference, error):
    samples = read_samples(b"#IID PAT MAT SuperPop\nA 0 0 EUR\nB 0 0 EUR\n", Path("test.psam"))
    assert requested_samples(samples, None, None) == ({("0", "A"), ("0", "B")},) * 2
    with pytest.raises(ValueError, match=error):
        requested_samples(samples, (Path("I.tsv"), scoring) if scoring else None, (Path("R.tsv"), reference))


def test_liftover_requires_evidence_and_preserves_counted_allele():
    effect = {"SNP": "rs1", "build": "GRCh37", "chromosome": "1", "position": "50",
              "effect_allele": "A", "other_allele": "T"}
    assert _target(effect, None, "GRCh38")[1] == "build_mismatch_requires_documented_remap"
    override = {"chromosome": "1", "position": "80", "effect_allele": "T", "other_allele": "A"}
    assert _target(effect, override, "GRCh38") == (("1", 80, "T", "A"), "")
    locus = Locus("1", 80, "A", "T")
    identity = {("1", 80, frozenset({"A", "T"})): 1}
    assert _harmonise(("1", 80, "T", "A"), [locus], identity, override) == (
        locus, "T", "documented", "",
    )
    multi = Locus("1", 80, "A", "T,G")
    assert _harmonise(("1", 80, "T", "A"), [multi], {}, override)[-1] == (
        "unsupported_reference_alleles"
    )


def test_ld_decimal_ties_and_unevaluable_pairs():
    ids = [("0", str(i)) for i in range(4)]
    pool = {snp: Locus("1", position, "G", "A") for position, snp in enumerate(("a", "b", "c", "d"), 1)}
    vectors = {"a": [0, 1, None, None], "b": [0, 1, 1, None], "c": [None, None, 1, 2], "d": [0, 1, 1, None]}
    dosage = {key: {snp: values[i] for snp, values in vectors.items()} for i, key in enumerate(ids)}
    pvalues = {"a": "", "b": "1e-450", "c": "1e-350", "d": "1e-450"}
    rows = [
        {"analysis_id": "A", "phenotype": "Trait", "primary_domain": "pigmentation", "SNP": snp,
         "qc_pass": 1, "domain_rank": 1, "discovery_pvalue": pvalues[snp],
         "variant_key": pool[snp].key("GRCh38")}
        for snp in reversed(list(pool))
    ]
    _ld_clump(rows, pool, dosage, ids, 0.8, 1)
    by_snp = {row["SNP"]: row for row in rows}
    assert by_snp["b"]["reason"] == "retained"
    assert by_snp["a"]["pvalue_status"] == "missing"
    assert by_snp["d"]["ld_index_snp"] == "b"
    assert by_snp["c"]["reason"] == "ld_unevaluable"
