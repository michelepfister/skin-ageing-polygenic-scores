from __future__ import annotations

from pipeline.uniprot_mapping import map_genes_to_uniprot


class _FakeResponse:
    def __init__(self, text: str):
        self.text = text

    def raise_for_status(self):
        pass


class _FakeSession:
    def __init__(self, responses: dict[str, str]):
        self.responses = responses
        self.calls = 0

    def get(self, url, params=None, timeout=None):
        self.calls += 1
        query = params["query"]
        gene = query.split(" ")[0].split(":")[1]
        return _FakeResponse(self.responses.get(gene, "Entry\n"))


def test_map_genes_to_uniprot_uses_cache(tmp_path, monkeypatch):
    cache_file = tmp_path / "uniprot_cache.json"
    fake_session = _FakeSession({"GSTP1": "Entry\tGene Names\nP09211\tGSTP1\n"})
    monkeypatch.setattr("pipeline.uniprot_mapping.requests.Session", lambda: fake_session)

    result1 = map_genes_to_uniprot(["GSTP1"], cache_file=cache_file)
    assert result1 == {"GSTP1": "P09211"}
    assert fake_session.calls == 1

    # Second call should be served entirely from the cache file, no new HTTP calls.
    result2 = map_genes_to_uniprot(["GSTP1"], cache_file=cache_file)
    assert result2 == {"GSTP1": "P09211"}
    assert fake_session.calls == 1
    assert cache_file.exists()


def test_map_genes_to_uniprot_handles_no_match(tmp_path, monkeypatch):
    cache_file = tmp_path / "uniprot_cache.json"
    fake_session = _FakeSession({})
    monkeypatch.setattr("pipeline.uniprot_mapping.requests.Session", lambda: fake_session)

    statuses = {}
    result = map_genes_to_uniprot(["UNKNOWN_GENE"], cache_file=cache_file, statuses=statuses)
    assert result == {"UNKNOWN_GENE": None}
    assert statuses == {"UNKNOWN_GENE": "confirmed_no_mapping"}
    fake_session.responses["UNKNOWN_GENE"] = "Invalid server response"
    map_genes_to_uniprot(["UNKNOWN_GENE"], cache_file=cache_file, use_cache=False, statuses=statuses)
    assert statuses == {"UNKNOWN_GENE": "request_failed"}
    map_genes_to_uniprot(["UNKNOWN_GENE"], cache_file=cache_file, statuses=statuses)
    assert statuses == {"UNKNOWN_GENE": "confirmed_no_mapping"}
    assert fake_session.calls == 2
