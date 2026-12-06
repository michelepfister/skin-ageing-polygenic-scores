from __future__ import annotations

import pandas as pd
import pytest

from pipeline import config
from pipeline.pathway_evidence import classify_pathways, score_pathway_evidence

DIRECT_EXAMPLES = {
    "genomic_stability": "R-HSA-73894",  # DNA Repair
    "mitochondrial_function": "R-HSA-1592230",  # Mitochondrial biogenesis
    "cellular_senescence": "R-HSA-2559583",  # Cellular Senescence
    "inflammation": "R-HSA-449147",  # Signaling by Interleukins
    "oxidative_stress": "R-HSA-3299685",  # Detoxification of Reactive Oxygen Species
    "barrier_epidermal_maintenance": "R-HSA-6809371",  # Formation of the cornified envelope
    "extracellular_matrix": "R-HSA-1474290",  # Collagen formation
    "pigmentation": "R-HSA-5662702",  # Melanin biosynthesis
}


@pytest.mark.parametrize("domain", config.BIOLOGICAL_DOMAINS)
def test_equivalent_pathway_tiers_in_every_domain(domain):
    assert set(config.PATHWAY_DOMAIN_IDS) == set(config.BIOLOGICAL_DOMAINS)
    direct = {DIRECT_EXAMPLES[domain]}
    related = config.PATHWAY_DOMAIN_IDS[domain]["related"]
    assert classify_pathways(direct | related, domain) == (3, config.PATHWAY_REASON_DIRECT, direct)
    assert classify_pathways(related, domain) == (2, config.PATHWAY_REASON_RELATED, related)
    assert classify_pathways({"R-HSA-112316"}, domain) == (1, config.PATHWAY_REASON_OTHER, set())
    assert classify_pathways(set(), domain) == (0, config.PATHWAY_REASON_NO_ANNOTATION, set())


def _fake_uniprot_mapping(genes, use_cache=True, statuses=None):
    mapping = {
        "GSTP1": "UNIPROT_GSTP1",
        "GSTM2": "UNIPROT_GSTM2",
        "APOE": "UNIPROT_APOE",
        "CABIN1": "UNIPROT_CABIN1",
        "GSS": "UNIPROT_GSS",
        "GSR": "P00390",
        "UNKNOWN_GENE": "UNIPROT_UNKNOWN",
    }
    return {gene: mapping.get(gene) for gene in genes}


def test_score_pathway_evidence(monkeypatch, reactome_sample, tmp_path):
    monkeypatch.setattr("pipeline.pathway_evidence.map_genes_to_uniprot", _fake_uniprot_mapping)
    source = tmp_path / "reactome.tsv"
    source.write_text(
        reactome_sample.read_text()
        + "P00390-1\tR-HSA-3299685\turl\tDetoxification of Reactive Oxygen Species\tTAS\tHomo sapiens\n"
        + "P00390-2\tR-HSA-3299685\turl\tDetoxification of Reactive Oxygen Species\tTAS\tHomo sapiens\n"
    )
    filtered_snps = pd.DataFrame({
        "SNP": ["rs1"],
        "GENE(S)": ["GSTP1, GSTM2, APOE, CABIN1, GSS, GSR, PSEUDOGENE1, UNKNOWN_GENE"],
    })

    result = score_pathway_evidence(filtered_snps, reactome_file=source)
    assert len(result) == 8 * len(config.BIOLOGICAL_DOMAINS)
    indexed = result.set_index(["GENE", "PRIMARY_DOMAIN"])
    assert indexed.index.is_unique
    assert indexed.loc[("GSTP1", "oxidative_stress"), "PATHWAY_SCORE"] == 3
    assert indexed.loc[("GSTM2", "oxidative_stress"), "PATHWAY_SCORE"] == 3
    assert indexed.loc[("APOE", "oxidative_stress"), "PATHWAY_SCORE"] == 1
    assert indexed.loc[("CABIN1", "cellular_senescence"), "PATHWAY_SCORE"] == 3
    assert indexed.loc[("CABIN1", "oxidative_stress"), "PATHWAY_SCORE"] == 1
    assert indexed.loc[("GSS", "oxidative_stress"), "PATHWAY_SCORE"] == 0  # Fixture only maps mouse.
    assert indexed.loc[
        ("PSEUDOGENE1", "oxidative_stress"), "PATHWAY_REASON"
    ] == config.PATHWAY_REASON_NO_UNIPROT
    assert indexed.loc[
        ("UNKNOWN_GENE", "oxidative_stress"), "PATHWAY_REASON"
    ] == config.PATHWAY_REASON_NO_ANNOTATION
    gsr = indexed.loc[("GSR", "oxidative_stress")]
    assert gsr["PATHWAY_SCORE"] == 3
    assert gsr["PATHWAY_REASON"] == config.PATHWAY_REASON_DIRECT
    assert gsr["RELEVANT_REACTOME_IDS"] == "R-HSA-3299685"
    assert indexed.loc[("GSR", "inflammation"), "PATHWAY_SCORE"] == 1

    without_isoforms = score_pathway_evidence(filtered_snps, reactome_file=reactome_sample)
    assert set(without_isoforms.loc[without_isoforms["GENE"] == "GSR", "PATHWAY_SCORE"]) == {0}
