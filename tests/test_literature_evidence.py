from __future__ import annotations

import pandas as pd

from pipeline.literature_evidence import literature_score, score_literature_evidence


def test_literature_score_bins():
    assert literature_score(0) == 0
    assert literature_score(1) == 1
    assert literature_score(10) == 1
    assert literature_score(11) == 2
    assert literature_score(100) == 2
    assert literature_score(101) == 3


def _fake_get_literature_evidence(genes, cache_file=None, use_cache=True, statuses=None):
    fake_counts = {"APOE": 3953, "GSTP1": 830, "GSTO1": 93, "CABIN1": 6, "NOHITS": 0}
    return {gene: (fake_counts.get(gene, 0), ["1234", "5678"]) for gene in genes}


def test_score_literature_evidence(monkeypatch):
    monkeypatch.setattr(
        "pipeline.literature_evidence.get_literature_evidence", _fake_get_literature_evidence
    )

    filtered_snps = pd.DataFrame(
        {"SNP": ["rs1"], "GENE(S)": ["APOE, GSTP1, GSTO1, CABIN1, NOHITS"]}
    )
    result = score_literature_evidence(filtered_snps)
    scores = dict(zip(result["GENE"], result["LITERATURE_SCORE"]))

    assert scores["APOE"] == 3
    assert scores["GSTP1"] == 3
    assert scores["GSTO1"] == 2
    assert scores["CABIN1"] == 1
    assert scores["NOHITS"] == 0
