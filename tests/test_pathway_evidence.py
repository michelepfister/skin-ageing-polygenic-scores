from __future__ import annotations

import pandas as pd

from pipeline import config
from pipeline.pathway_evidence import apply_curated_override, classify_pathways, score_pathway_evidence


def test_classify_pathways_tiers():
    assert classify_pathways([])[0:2] == (0, config.PATHWAY_REASON_NO_ANNOTATION)
    assert classify_pathways(["Glutathione conjugation"])[0:2] == (3, config.PATHWAY_REASON_DIRECT)
    assert classify_pathways(["Cellular Senescence"])[0:2] == (2, config.PATHWAY_REASON_RELATED)
    assert classify_pathways(["Plasma lipoprotein assembly"])[0:2] == (2, config.PATHWAY_REASON_RELATED)
    assert classify_pathways(["Neuronal System"])[0:2] == (1, config.PATHWAY_REASON_INDIRECT)


def test_apply_curated_override_only_kicks_in_as_a_fallback():
    # GSR has no automatic pathway evidence -> the curated override applies.
    score, reason, pathways = apply_curated_override("GSR", 0, config.PATHWAY_REASON_NO_ANNOTATION, [])
    assert score == 3
    assert "curated" in reason.lower()
    assert pathways == config.PATHWAY_CURATED_OVERRIDES["GSR"]["pathways"]

    # If automatic mapping already found equal-or-better evidence, it is kept.
    score, reason, pathways = apply_curated_override(
        "GSR", 3, config.PATHWAY_REASON_DIRECT, ["Some real pathway"]
    )
    assert score == 3
    assert reason == config.PATHWAY_REASON_DIRECT
    assert pathways == ["Some real pathway"]

    # Genes without a curated override are returned unchanged.
    score, reason, pathways = apply_curated_override("GSTP1", 1, config.PATHWAY_REASON_INDIRECT, [])
    assert (score, reason, pathways) == (1, config.PATHWAY_REASON_INDIRECT, [])


def _fake_uniprot_mapping(genes, use_cache=True, statuses=None):
    mapping = {
        "GSTP1": "UNIPROT_GSTP1",
        "GSTM2": "UNIPROT_GSTM2",
        "APOE": "UNIPROT_APOE",
        "CABIN1": "UNIPROT_CABIN1",
        "GSS": "UNIPROT_GSS",
        "GSR": "UNIPROT_GSR",
        "PSEUDOGENE1": None,
        "UNKNOWN_GENE": "UNIPROT_UNKNOWN",
    }
    return {gene: mapping.get(gene) for gene in genes}


def test_score_pathway_evidence(monkeypatch, reactome_sample):
    monkeypatch.setattr("pipeline.pathway_evidence.map_genes_to_uniprot", _fake_uniprot_mapping)

    filtered_snps = pd.DataFrame(
        {
            "SNP": ["rs1"],
            "GENE(S)": ["GSTP1, GSTM2, APOE, CABIN1, GSS, GSR, PSEUDOGENE1, UNKNOWN_GENE"],
        }
    )

    result = score_pathway_evidence(filtered_snps, reactome_file=reactome_sample)
    scores = dict(zip(result["GENE"], result["PATHWAY_SCORE"]))
    reasons = dict(zip(result["GENE"], result["PATHWAY_REASON"]))

    assert scores["GSTP1"] == 3
    assert scores["GSTM2"] == 3
    # APOE's "Plasma lipoprotein assembly" pathway matches the lipid-metabolism
    # related-category keywords, so it now scores as tier-2 related evidence.
    assert scores["APOE"] == 2
    assert reasons["APOE"] == config.PATHWAY_REASON_RELATED
    assert scores["CABIN1"] == 2
    assert scores["GSS"] == 0  # only a mouse pathway exists for this UniProt ID
    assert reasons["GSS"] == config.PATHWAY_REASON_NO_ANNOTATION

    # GSR has no Reactome rows at all in the fixture, so the automatic lookup
    # would score 0 - the curated fallback must kick in instead.
    assert scores["GSR"] == 3
    assert "curated" in reasons["GSR"].lower()

    assert scores["PSEUDOGENE1"] == 0
    assert reasons["PSEUDOGENE1"] == config.PATHWAY_REASON_NO_UNIPROT
    assert scores["UNKNOWN_GENE"] == 0
    assert reasons["UNKNOWN_GENE"] == config.PATHWAY_REASON_NO_ANNOTATION
