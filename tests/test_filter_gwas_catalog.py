from __future__ import annotations

import pandas as pd
from pandas.testing import assert_frame_equal

from pipeline import config
from pipeline.filter_gwas_catalog import (
    deduplicate_by_min_pvalue,
    filter_gwas_catalog,
    filter_gwas_domains,
)


def _filter_oxidative_stress(gwas_catalog_sample):
    return filter_gwas_catalog(
        gwas_catalog_file=gwas_catalog_sample,
        domain_name="oxidative_stress",
    )


def test_filter_gwas_catalog_requires_both_gene_and_keyword_match(gwas_catalog_sample):
    result = _filter_oxidative_stress(gwas_catalog_sample)

    # Study B (TCF7L2 / type 2 diabetes) matches neither a seed gene nor a keyword.
    assert "rs7903146" not in set(result["SNP"])

    # Study A matches both a seed gene (GSTP1) and a keyword ("oxidative stress").
    assert "rs1695" in set(result["SNP"])
    row_a = result[result["SNP"] == "rs1695"].iloc[0]
    assert row_a["MATCH_REASON"] == "gene match, keyword match"

    # Study C matches a seed gene (GSTM1) but the trait ("Type 2 diabetes") is
    # unrelated to oxidative stress/glutathione, so it must be excluded (a
    # gene-only filter would otherwise be swamped by pleiotropic genes).
    assert "rs9999999" not in set(result["SNP"])

    # Study G matches the "reactive oxygen species" keyword but the mapped
    # gene is not a seed gene, so it must also be excluded.
    assert "rs2222222" not in set(result["SNP"])


def test_filter_gwas_catalog_explodes_multiple_rsids(gwas_catalog_sample):
    result = _filter_oxidative_stress(gwas_catalog_sample)

    # Study F lists two rsIDs in the SNPS field; both should become separate rows.
    matches = result[result["GENE(S)"] == "GSTM5"]
    assert set(matches["SNP"]) == {"rs11807", "rs929166"}


def test_filter_gwas_catalog_preserves_multi_gene_field(gwas_catalog_sample):
    result = _filter_oxidative_stress(gwas_catalog_sample)

    row_e = result[result["SNP"] == "rs3815026"].iloc[0]
    assert row_e["GENE(S)"] == "GSTM2, GSTM1"


def test_filter_gwas_catalog_resolves_duplicate_snps_by_min_pvalue(gwas_catalog_sample):
    result = _filter_oxidative_stress(gwas_catalog_sample)

    # Studies A and H both report rs1695; only the lower p-value (5E-15,
    # study A) should be kept, and this must happen before any downstream
    # evidence-scoring step sees the data.
    matches = result[result["SNP"] == "rs1695"]
    assert len(matches) == 1
    assert matches.iloc[0]["GWAS_P_VALUE"] == "5E-15"
    assert matches.iloc[0]["STUDY"] == "Test study A"


def test_deduplicate_by_min_pvalue_keeps_lowest_pvalue_per_snp():
    import pandas as pd

    df = pd.DataFrame(
        {
            "SNP": ["rs1", "rs1", "rs2"],
            "GWAS_P_VALUE": ["1E-5", "1E-20", "5E-8"],
            "STUDY": ["weaker", "stronger", "only"],
        }
    )
    deduplicated = deduplicate_by_min_pvalue(df)

    assert len(deduplicated) == 2
    rs1_row = deduplicated[deduplicated["SNP"] == "rs1"].iloc[0]
    assert rs1_row["STUDY"] == "stronger"


def test_custom_domain_still_requires_gene_and_keyword(gwas_catalog_sample):
    result = filter_gwas_catalog(
        gwas_catalog_file=gwas_catalog_sample,
        domain_name="metabolic",
        genes=["TCF7L2", "GSTM1"],
        keywords=["diabetes"],
    )

    assert set(result["SNP"]) == {"rs7903146", "rs9999999"}
    assert set(result["DOMAIN_TAGS"]) == {"metabolic"}
    assert set(result["PRIMARY_DOMAIN"]) == {"metabolic"}


def test_multi_domain_merge_aggregates_tags_and_keeps_lowest_pvalue(gwas_catalog_sample):
    # Temporarily use two test domains whose gene/keyword pairs both select
    # rs1695, and one of which additionally selects rs3815026.
    from pipeline import config

    original = config.BIOLOGICAL_DOMAINS
    config.BIOLOGICAL_DOMAINS = {
        "domain_a": {"genes": ["GSTP1"], "keywords": ["oxidative stress"]},
        "domain_b": {
            "genes": ["GSTP1", "GSTM2"],
            "keywords": ["oxidative stress"],
        },
    }
    try:
        result = filter_gwas_domains(
            gwas_catalog_file=gwas_catalog_sample,
            domain_names=["domain_a", "domain_b"],
        )
    finally:
        config.BIOLOGICAL_DOMAINS = original

    rs1695 = result[result["SNP"] == "rs1695"].iloc[0]
    assert rs1695["GWAS_P_VALUE"] == "5E-15"
    assert rs1695["DOMAIN_TAGS"] == "domain_a; domain_b"
    assert rs1695["PRIMARY_DOMAIN"] == "domain_a"


def test_default_domain_set_is_balanced_and_includes_oxidative_stress():
    from pipeline import config

    assert config.DEFAULT_DOMAIN_NAME != "oxidative_stress"
    assert set(config.DEFAULT_DOMAIN_NAMES) == set(config.BIOLOGICAL_DOMAINS)
    assert "oxidative_stress" in config.DEFAULT_DOMAIN_NAMES
    assert "pigmentation" in config.DEFAULT_DOMAIN_NAMES
    assert len(config.DEFAULT_DOMAIN_NAMES) == 8


def test_default_multi_domain_filter_includes_oxidative_hits(gwas_catalog_sample):
    result = filter_gwas_domains(gwas_catalog_file=gwas_catalog_sample)

    assert "rs1695" in set(result["SNP"])
    assert result.loc[result["SNP"] == "rs1695", "PRIMARY_DOMAIN"].iloc[0] == (
        "oxidative_stress"
    )


def test_exact_pvalues_and_pre_deduplication_ledger(tmp_path, monkeypatch, gwas_catalog_sample):
    source = pd.read_csv(gwas_catalog_sample, sep="\t", dtype=str, keep_default_na=False)
    seed = source.loc[source["STUDY"].eq("Test study A")].iloc[0].to_dict()
    records = [
        {**seed, "STUDY": study, "P-VALUE": pvalue, "OR or BETA": effect}
        for study, pvalue, effect in [
            ("Weaker", "1e-350", "0.1"), ("Tied B", "1e-450", "-0.2"),
            ("Tied A", "1e-450", "-0.3"), ("Invalid", "bad", ""), ("Missing", "", "NA"),
        ]
    ]
    domain = {"genes": ["GSTP1"], "keywords": ["oxidative stress"]}
    monkeypatch.setattr(config, "BIOLOGICAL_DOMAINS", {"a": domain, "b": domain})
    monkeypatch.setattr(config, "DOMAIN_PRIORITY", ("b", "a"))
    raw, ledger_path = tmp_path / "source.tsv", tmp_path / "ledger.tsv"
    pd.DataFrame(records).to_csv(raw, index=False, sep="\t")
    first = filter_gwas_domains(raw, ["a", "b"], chunksize=2, ledger_path=ledger_path)
    ledger = pd.read_csv(ledger_path, sep="\t", dtype=str, keep_default_na=False)
    assert len(ledger) == ledger.GWAS_ASSOCIATION_ID.nunique() == 5
    assert set(ledger.MATCHED_DOMAIN_TAGS) == {"b; a"}
    assert ledger["OR or BETA"].tolist() == ["0.1", "-0.2", "-0.3", "", "NA"]
    assert first.loc[0, "STUDY"] == "Tied A"
    assert first.loc[0, "PRIMARY_DOMAIN"] == "b"
    assert first.loc[0, "GWAS_ASSOCIATION_ID"] == ledger.loc[2, "GWAS_ASSOCIATION_ID"]
    pd.DataFrame(records[::-1]).to_csv(raw, index=False, sep="\t")
    second = filter_gwas_domains(raw, ["b", "a"], chunksize=3)
    assert_frame_equal(first.drop(columns="GWAS_ASSOCIATION_ID"), second.drop(columns="GWAS_ASSOCIATION_ID"))


def test_bad_pvalues_sort_after_valid_and_remain_auditable():
    source = pd.DataFrame({"SNP": ["rs1"] * 6, "GWAS_P_VALUE": ["-1", "Inf", "NaN", "bad", "", "1"]})
    assert deduplicate_by_min_pvalue(source).loc[0, "GWAS_P_VALUE"] == "1"
