from __future__ import annotations

import requests

from pipeline import config
from pipeline.pubmed_client import build_query_term, get_literature_evidence


class _FakeResponse:
    def __init__(self, payload):
        self._payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self._payload


def test_get_literature_evidence_uses_cache(tmp_path, monkeypatch):
    cache_file = tmp_path / "pubmed_cache.json"
    calls = {"count": 0}

    def fake_get(url, params=None, timeout=None):
        calls["count"] += 1
        return _FakeResponse(
            {"esearchresult": {"count": "830", "idlist": ["1", "2", "3"]}}
        )

    monkeypatch.setattr("pipeline.pubmed_client.requests.get", fake_get)
    monkeypatch.setattr("pipeline.pubmed_client.time.sleep", lambda *_: None)

    result1 = get_literature_evidence(["GSTP1"], cache_file=cache_file)
    assert result1["GSTP1"][0] == 830
    assert calls["count"] == 1

    result2 = get_literature_evidence(["GSTP1"], cache_file=cache_file)
    assert result2["GSTP1"][0] == 830
    assert calls["count"] == 1  # served from cache, no new HTTP call


def test_get_literature_evidence_handles_request_failure(tmp_path, monkeypatch):
    cache_file = tmp_path / "pubmed_cache.json"

    def fake_get(url, params=None, timeout=None):
        raise requests.exceptions.ConnectionError("network down")

    monkeypatch.setattr("pipeline.pubmed_client.requests.get", fake_get)
    monkeypatch.setattr("pipeline.pubmed_client.time.sleep", lambda *_: None)

    statuses = {}
    result = get_literature_evidence(["GSTP1"], cache_file=cache_file, statuses=statuses)
    assert result["GSTP1"] == (0, [])
    assert statuses == {"GSTP1": "request_failed"}
    assert not cache_file.exists()

    monkeypatch.setattr("pipeline.pubmed_client.requests.get", lambda *a, **kw: _FakeResponse(
        {"esearchresult": {"count": "0", "idlist": []}}
    ))
    get_literature_evidence(["GSTP1"], cache_file=cache_file, statuses=statuses)
    assert statuses == {"GSTP1": "confirmed_zero_hits"}
    assert cache_file.exists()

    monkeypatch.setattr("pipeline.pubmed_client.requests.get", fake_get)
    get_literature_evidence(["GSTP1"], cache_file=cache_file, statuses=statuses)
    assert statuses == {"GSTP1": "confirmed_zero_hits"}
    get_literature_evidence(["GSTP1"], cache_file=cache_file, use_cache=False, statuses=statuses)
    assert statuses == {"GSTP1": "request_failed"}


def test_pubmed_vocabulary_balances_all_longevity_domains():
    groups = config.PUBMED_CONTEXT_KEYWORDS_BY_DOMAIN

    assert set(groups) == set(config.BIOLOGICAL_DOMAINS)
    assert len({len(keywords) for keywords in groups.values()}) == 1
    assert "oxidative stress" in groups["oxidative_stress"]
    assert "DNA damage" in groups["genomic_stability"]
    assert "cellular senescence" in groups["cellular_senescence"]
    assert "skin barrier" in groups["barrier_epidermal_maintenance"]

    query = build_query_term("TP53", config.PUBMED_CONTEXT_KEYWORDS)
    for keywords in groups.values():
        for keyword in keywords:
            assert f'"{keyword}"[Title/Abstract]' in query


def test_cache_is_invalidated_when_query_vocabulary_changes(tmp_path, monkeypatch):
    cache_file = tmp_path / "pubmed_cache.json"
    calls = {"count": 0}

    def fake_get(url, params=None, timeout=None):
        calls["count"] += 1
        return _FakeResponse({"esearchresult": {"count": "1", "idlist": ["1"]}})

    monkeypatch.setattr("pipeline.pubmed_client.requests.get", fake_get)
    monkeypatch.setattr("pipeline.pubmed_client.time.sleep", lambda *_: None)

    get_literature_evidence(["TP53"], cache_file=cache_file)
    monkeypatch.setattr(config, "PUBMED_CONTEXT_KEYWORDS", ["different context"])
    get_literature_evidence(["TP53"], cache_file=cache_file)

    assert calls["count"] == 2
