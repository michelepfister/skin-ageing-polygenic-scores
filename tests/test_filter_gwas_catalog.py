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


def test_filter_gwas_catalog_excludes_multi_snp_record_from_selection(gwas_catalog_sample, tmp_path):
    # Study F is a haplotype record ("rs11807; rs929166") with no single-SNP
    # association for either SNP, so neither may be selected from it.
    result = _filter_oxidative_stress(gwas_catalog_sample)
    assert not set(result["SNP"]) & {"rs11807", "rs929166"}

    supplement_path = tmp_path / "multi.tsv"
    filter_gwas_domains(gwas_catalog_sample, ["oxidative_stress"], multi_snp_path=supplement_path)
    supplement = pd.read_csv(supplement_path, sep="\t", dtype=str, keep_default_na=False)
    assert set(supplement["SNP"]) == {"rs11807", "rs929166"}
    assert set(supplement["ASSOCIATION_TYPE"]) == {"multi_snp_haplotype"}
    assert set(supplement["JOINT_P_VALUE_RAW"]) == {"9E-40"}
    assert set(supplement["HAS_SINGLE_SNP_SELECTION"]) == {"False"}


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


# --- Multi-SNP records (haplotypes and SNP x SNP interactions) -------------

import pytest  # noqa: E402

from pipeline.filter_gwas_catalog import classify_snps_field  # noqa: E402


@pytest.mark.parametrize(
    ("snps", "expected"),
    [
        ("rs1695", "single_snp"),
        ("  rs1695  ", "single_snp"),
        ("rs1695; rs1695", "single_snp"),
        ("rs1805008; rs1805007; rs1805009", "multi_snp_haplotype"),
        ("rs1, rs2", "multi_snp_haplotype"),
        ("rs1; chr2:123456", "multi_snp_haplotype"),
        ("rs1 x rs2", "snp_x_snp_interaction"),
        ("rs1 X rs2", "snp_x_snp_interaction"),
        ("rs1 x chr2:123456", "snp_x_snp_interaction"),
        ("chr2:123456", "no_rsid"),
        ("", "no_rsid"),
    ],
)
def test_classify_snps_field(snps, expected):
    assert classify_snps_field(snps) == expected


def _write_catalog(tmp_path, gwas_catalog_sample, rows):
    """Write a small catalog of GSTP1 / oxidative-stress records with custom SNPS and p-values."""
    source = pd.read_csv(gwas_catalog_sample, sep="\t", dtype=str, keep_default_na=False)
    seed = source.loc[source["STUDY"].eq("Test study A")].iloc[0].to_dict()
    records = [
        {**seed, "STUDY": study, "SNPS": snps, "P-VALUE": pvalue,
         "STRONGEST SNP-RISK ALLELE": allele, "CHR_POS": position}
        for study, snps, pvalue, allele, position in rows
    ]
    path = tmp_path / "catalog.tsv"
    pd.DataFrame(records).to_csv(path, sep="\t", index=False)
    return path


def _run(path, tmp_path):
    ledger, supplement = tmp_path / "ledger.tsv", tmp_path / "multi.tsv"
    selected = filter_gwas_domains(path, ["oxidative_stress"], ledger_path=ledger, multi_snp_path=supplement)
    read = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)  # noqa: E731
    return selected, read(ledger), read(supplement)


def test_single_snp_record_is_selected_unchanged(tmp_path, gwas_catalog_sample):
    path = _write_catalog(tmp_path, gwas_catalog_sample, [("Single", "rs1", "1E-10", "rs1-A", "100")])
    selected, ledger, supplement = _run(path, tmp_path)
    assert selected["SNP"].tolist() == ["rs1"]
    row = selected.iloc[0]
    assert (
        row["GWAS_P_VALUE"], row["STRONGEST_SNP_RISK_ALLELE"], row["CHR_POS"]
    ) == ("1E-10", "rs1-A", "100")
    assert row["GWAS_ASSOCIATION_ID"] == ledger.loc[0, "GWAS_ASSOCIATION_ID"]
    assert supplement.empty


def test_haplotype_record_is_supplementary_only(tmp_path, gwas_catalog_sample):
    path = _write_catalog(
        tmp_path, gwas_catalog_sample, [("Haplotype", "rs1; rs2", "1E-30", "rs1-?; rs2-?", "100;200")]
    )
    selected, ledger, supplement = _run(path, tmp_path)
    assert selected.empty
    assert len(ledger) == 1  # still retained in the association ledger
    assert supplement["SNP"].tolist() == ["rs1", "rs2"]
    assert set(supplement["ASSOCIATION_TYPE"]) == {"multi_snp_haplotype"}
    assert set(supplement["MULTI_SNP_RSIDS"]) == {"rs1; rs2"}
    assert set(supplement["JOINT_P_VALUE_RAW"]) == {"1E-30"}
    assert set(supplement["CHR_POS_RAW"]) == {"100;200"}
    assert set(supplement["GWAS_ASSOCIATION_ID"]) == {ledger.loc[0, "GWAS_ASSOCIATION_ID"]}
    assert set(supplement["HAS_SINGLE_SNP_SELECTION"]) == {"False"}


def test_interaction_record_is_supplementary_only(tmp_path, gwas_catalog_sample):
    path = _write_catalog(
        tmp_path, gwas_catalog_sample, [("Interaction", "rs1 x rs2", "1E-30", "rs1-? x rs2-?", "100;200")]
    )
    selected, ledger, supplement = _run(path, tmp_path)
    assert selected.empty
    assert len(ledger) == 1
    assert supplement["SNP"].tolist() == ["rs1", "rs2"]
    assert set(supplement["ASSOCIATION_TYPE"]) == {"snp_x_snp_interaction"}


def test_snp_in_single_and_multi_snp_records_keeps_its_own_statistics(tmp_path, gwas_catalog_sample):
    # rs1 has a weaker single-SNP association and a much stronger joint haplotype
    # p-value; the joint statistic must not win the p-value deduplication.
    path = _write_catalog(
        tmp_path,
        gwas_catalog_sample,
        [
            ("Haplotype", "rs1; rs2", "1E-30", "rs1-?; rs2-?", "100;200"),
            ("Single rs1", "rs1", "1E-9", "rs1-T", "100"),
            ("Interaction", "rs1 x rs3", "1E-40", "rs1-? x rs3-?", "100;300"),
        ],
    )
    selected, ledger, supplement = _run(path, tmp_path)
    assert selected["SNP"].tolist() == ["rs1"]  # rs2 and rs3 have no single-SNP evidence
    row = selected.iloc[0]
    assert row["STUDY"] == "Single rs1"
    assert (row["GWAS_P_VALUE"], row["STRONGEST_SNP_RISK_ALLELE"], row["CHR_POS"]) == ("1E-9", "rs1-T", "100")
    single_id = ledger.loc[ledger["STUDY"].eq("Single rs1"), "GWAS_ASSOCIATION_ID"].item()
    assert row["GWAS_ASSOCIATION_ID"] == single_id
    flags = supplement.groupby("SNP")["HAS_SINGLE_SNP_SELECTION"].agg(set).to_dict()
    assert flags == {"rs1": {"True"}, "rs2": {"False"}, "rs3": {"False"}}
    assert len(ledger) == 3


def test_multi_snp_table_cannot_overwrite_ledger(tmp_path, gwas_catalog_sample):
    path = _write_catalog(tmp_path, gwas_catalog_sample, [("Single", "rs1", "1E-10", "rs1-A", "100")])
    same = tmp_path / "ledger.tsv"
    with pytest.raises(ValueError, match="multi-SNP table"):
        filter_gwas_domains(path, ["oxidative_stress"], ledger_path=same, multi_snp_path=same)


# ---------------------------------------------------------------------------
# Whole-word / whole-phrase trait keyword matching
# ---------------------------------------------------------------------------
from pipeline.filter_gwas_catalog import _compile_keyword_pattern  # noqa: E402


def _matches(keywords, trait):
    return bool(_compile_keyword_pattern(keywords).search(trait))


@pytest.mark.parametrize(
    ("keyword", "trait"),
    [
        ("redox", "Thioredoxin domain-containing protein 12 levels"),
        ("redox", "Peroxiredoxin-1 levels"),
        ("collagen", "Interstitial collagenase levels"),
        ("collagen", "72 kDa type IV collagenase levels"),
        ("collagen", "Procollagen galactosyltransferase 1 levels"),
        ("glutathione", "Hydroxyacylglutathione hydrolase, mitochondrial levels"),
        ("telomere", "Telomerase activity"),
        ("p16", "p16INK4a expression"),
    ],
)
def test_keyword_does_not_match_inside_a_longer_word(keyword, trait):
    assert not _matches([keyword], trait)


@pytest.mark.parametrize(
    ("keyword", "trait"),
    [
        ("redox", "Redox-regulatory protein FAM213A levels"),  # hyphen is a word boundary
        ("glutathione", "Glutathione S-transferase Mu 1 levels"),
        ("collagen", "Collagen alpha-1(I) chain levels"),
        ("telomere", "Leukocyte telomere length"),
        ("inflammatory", "Anti-inflammatory drug use"),
        ("oxidative stress", "OXIDATIVE STRESS markers"),  # case-insensitive
    ],
)
def test_keyword_matches_whole_word(keyword, trait):
    assert _matches([keyword], trait)


@pytest.mark.parametrize(
    ("keyword", "trait"),
    [
        ("telomere", "Telomeres"),
        ("cytokine", "Circulating cytokines"),
        ("fibroblast", "Dermal fibroblasts"),
        ("wrinkle", "Facial wrinkles"),
        ("dermal fibroblast", "Dermal fibroblasts in culture"),  # plural on the last word of a phrase
    ],
)
def test_keyword_accepts_regular_plural(keyword, trait):
    assert _matches([keyword], trait)


def test_plural_does_not_reopen_compound_matches():
    assert not _matches(["collagen"], "Collagenases")
    assert not _matches(["telomere"], "Telomeresque")


@pytest.mark.parametrize(
    ("keyword", "trait"),
    [
        ("cell-cycle arrest", "Cell cycle arrest"),
        ("cell-cycle arrest", "Cell-cycle arrest"),
        ("cell cycle arrest", "Cell-cycle arrest"),
        ("nf-kb", "NF-kB activation"),
        ("nf-kb", "NF kB activation"),
        ("nf-kb", "NFkB activation"),
        ("skin color", "Skin-color measurement"),
        ("double-strand break", "DNA double strand break repair"),
    ],
)
def test_keyword_treats_hyphen_and_space_alike(keyword, trait):
    assert _matches([keyword], trait)


def test_phrase_does_not_match_across_other_words():
    assert not _matches(["oxidative stress"], "Oxidative and nitrosative stress")
    assert not _matches(["skin color"], "Skin and hair color")


def test_empty_keyword_is_rejected():
    with pytest.raises(ValueError, match="must not be empty"):
        _compile_keyword_pattern(["  "])


@pytest.mark.parametrize(
    ("domain", "trait"),
    [
        ("extracellular_matrix", "Interstitial collagenase levels"),
        ("extracellular_matrix", "72 kDa type IV collagenase levels"),
        ("extracellular_matrix", "Procollagen galactosyltransferase 1 levels (COLGALT1.5638.23.3)"),
        ("oxidative_stress", "Thioredoxin domain-containing protein 12 levels"),
        ("oxidative_stress", "Thioredoxin-dependent peroxide reductase, mitochondrial levels"),
        ("oxidative_stress", "Peroxiredoxin-1 levels"),
        ("oxidative_stress", "Hydroxyacylglutathione hydrolase, mitochondrial levels"),
        ("oxidative_stress", "Redox-regulatory protein FAM213A levels"),
    ],
)
def test_configured_domain_keywords_cover_intended_compound_traits(domain, trait):
    assert _matches(config.BIOLOGICAL_DOMAINS[domain]["keywords"], trait)


def _write_trait_catalog(tmp_path, gwas_catalog_sample, traits):
    source = pd.read_csv(gwas_catalog_sample, sep="\t", dtype=str, keep_default_na=False)
    seed = source.loc[source["STUDY"].eq("Test study A")].iloc[0].to_dict()
    records = [
        {**seed, "STUDY": f"Study {i}", "SNPS": f"rs{i}", "DISEASE/TRAIT": trait,
         "STRONGEST SNP-RISK ALLELE": f"rs{i}-A"}
        for i, trait in enumerate(traits, start=1)
    ]
    path = tmp_path / "catalog.tsv"
    pd.DataFrame(records).to_csv(path, sep="\t", index=False)
    return path


def test_catalog_filter_uses_whole_word_keywords(tmp_path, gwas_catalog_sample):
    path = _write_trait_catalog(
        tmp_path, gwas_catalog_sample,
        ["Thioredoxin levels", "Redox state", "Peroxiredoxins in plasma"],
    )
    redox_only = filter_gwas_catalog(path, genes=["GSTP1"], keywords=["redox"])
    assert redox_only["SNP"].tolist() == ["rs2"]
    explicit = filter_gwas_catalog(path, genes=["GSTP1"], keywords=["thioredoxin", "peroxiredoxin"])
    assert sorted(explicit["SNP"]) == ["rs1", "rs3"]
