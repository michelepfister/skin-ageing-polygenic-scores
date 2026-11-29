import csv
import hashlib
import json

import pytest

from pipeline.gwas_effects import CATALOG_COLUMNS, EFFECT_COLUMNS, _validated_effect, run_gwas_effects


def write_tsv(path, columns, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def association(rsid, trait):
    return {
        "SNPS": rsid, "DISEASE/TRAIT": trait, "PUBMEDID": "123", "STUDY": "example paper",
        "INITIAL SAMPLE SIZE": "100 people", "OR or BETA": "0.2", "95% CI (TEXT)": "unit decrease",
        "STRONGEST SNP-RISK ALLELE": f"{rsid}-A", "CHR_ID": "1", "CHR_POS": "10", "P-VALUE": "1e-450",
    }


def summary_row(rsid, value, **extra):
    return {
        "rsid": rsid, "chromosome": "chr1", "base_pair_location": "10",
        "effect_allele": "A", "other_allele": "G", "p_value": "1e-450", "beta": value, **extra,
    }


def setup_sources(folder):
    candidates, ledger, catalog, step1 = (folder / f"{name}.tsv" for name in ("7", "ledger", "catalog", "1"))
    rows = [association(f"rs{i}", "Prioritisation trait") for i in range(1, 7)]
    write_tsv(catalog, CATALOG_COLUMNS, rows + [association("rs2", "Chosen trait")])
    write_tsv(ledger, ("GWAS_ASSOCIATION_ID", *CATALOG_COLUMNS), [
        {"GWAS_ASSOCIATION_ID": f"ledger{i}", **row} for i, row in enumerate(rows, 1)
    ])
    write_tsv(candidates, ("SNP", "PRIMARY_DOMAIN", "DOMAIN_RANK", "GWAS_ASSOCIATION_ID"), [
        {"SNP": f"rs{i}", "PRIMARY_DOMAIN": "pigmentation" if i < 4 else "inflammation",
         "DOMAIN_RANK": i, "GWAS_ASSOCIATION_ID": f"ledger{i}"}
        for i in range(1, 7)
    ])
    return candidates, ledger, catalog, step1


def test_discovery_scans_outside_ledger_and_waits_for_choice(tmp_path):
    out = tmp_path / "discovery"
    metadata = run_gwas_effects(*setup_sources(tmp_path), out)
    assert metadata["status"] == "awaiting_analysis_choice"
    rows = {row["DISEASE/TRAIT"]: row for row in read_tsv(out / "catalog_coverage.tsv")}
    assert rows["Chosen trait"]["numeric_nonzero_single_snp_matches"] == "1"
    assert rows["Prioritisation trait"]["matched_snps"] == "6"
    assert metadata["ledger_lineage"] == {"ledger_match": 6}
    assert not (out / "verified_effects.tsv").exists()


def test_curate_one_effect_per_snp_with_audits(tmp_path):
    inputs = setup_sources(tmp_path)
    effects_file = tmp_path / "summary.tsv"
    rows = [
        summary_row("rs1", "-0.25", analysis_id="analysis"),
        summary_row("rs1", "-0.250", analysis_id="analysis"),
        summary_row("rs2", "0.3", analysis_id="analysis"),
        summary_row("rs3", "0.1", analysis_id="analysis"),
        summary_row("rs3", "0.2", analysis_id="analysis"),
        summary_row("rs4", "0.25", analysis_id="different analysis"),
        summary_row("rs5", "0.25", analysis_id="analysis", other_allele="A"),
    ]
    settings = {
        "analysis_id": "analysis", "phenotype": "Chosen trait", "build": "GRCh38",
        "higher_phenotype_means": "more of the trait", "ancestry": "European",
        "units": "score points", "model": "additive_per_allele", "effect_type": "signed_beta",
        "source_file": effects_file.name, "source_url": "https://example.org/discovery.tsv",
        "verification_evidence": "Fixture methods identify dosage allele and signed outcome-scale beta.",
    }
    settings_path = tmp_path / "settings.json"
    selected_sets = []
    for index, ordered in enumerate((rows, rows[::-1])):
        write_tsv(effects_file, (*EFFECT_COLUMNS, "beta", "analysis_id"), ordered)
        with effects_file.open("a") as file:
            file.write("bad\trow\n")
        settings["source_sha256"] = hashlib.sha256(effects_file.read_bytes()).hexdigest()
        settings_path.write_text(json.dumps(settings))
        out = tmp_path / f"results{index}"
        result = run_gwas_effects(*inputs, out, settings_path)
        assert result["verified_counts_by_domain"] == {"inflammation": 0, "pigmentation": 2}
        assert result["malformed_effect_records"] == 1
        effects = read_tsv(out / "verified_effects.tsv")
        selected_sets.append({row["SNP"]: row["scientific_key"] for row in effects})
        assert {row["SNP"]: float(row["signed_effect"]) for row in effects} == {"rs1": -0.25, "rs2": 0.3}
        assert result["effect_audit_reasons"] == {
            "selected": 2, "duplicate_scientific_association": 1, "conflicting_source_effects": 2,
            "incompatible_source_analysis": 1, "invalid_or_ambiguous_alleles": 1,
            "no_effect_in_discovery_source": 1,
        }
        assert effects[0]["discovery_pvalue"] == "1E-450"
        assert effects[0]["prioritisation_association_id"] == "ledger1"
    assert selected_sets[0] == selected_sets[1]
    effects_file.write_text("changed")
    with pytest.raises(ValueError, match="lacks columns"):
        run_gwas_effects(*inputs, tmp_path / "failed", settings_path)
    assert not (tmp_path / "failed").exists()


@pytest.mark.parametrize("kind,value,expected", [
    ("signed_beta", "-0.12", "decrease"), ("signed_beta", "0.12", "increase"),
    ("log_odds_beta", "-0.2", "decrease"), ("odds_ratio", "0.8", "decrease"),
    ("odds_ratio", "1.2", "increase"), ("odds_ratio", "0", "invalid_effect_value"),
    ("odds_ratio", "1", "zero_signed_effect"), ("signed_beta", "Infinity", "invalid_effect_value"),
    ("signed_beta", "0.2 unit decrease", "invalid_effect_value"),
])
def test_sign_and_effect_encoding(kind, value, expected):
    fields, reason = _validated_effect(summary_row("rs1", value, odds_ratio=value), kind)
    assert (reason or fields["direction"]) == expected
