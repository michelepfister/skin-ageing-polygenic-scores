"""Helper for querying PubMed hit counts via the NCBI E-utilities API.

Used by Step 2.4a (literature evidence). Results are cached to a local JSON
file (see ``pipeline.config.PUBMED_CACHE_FILE``) so that repeated pipeline
runs do not repeatedly hit the NCBI API.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

import requests

from pipeline import config
from pipeline.utils import get_logger

logger = get_logger(__name__)

REQUEST_TIMEOUT = 30
# Without an API key, NCBI allows at most 3 requests/second; with a key, 10/second.
DELAY_WITHOUT_KEY = 0.34
DELAY_WITH_KEY = 0.11


def _load_cache(cache_file: Path) -> dict:
    if cache_file.exists():
        with cache_file.open() as fh:
            return json.load(fh)
    return {}


def _save_cache(cache_file: Path, cache: dict) -> None:
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    with cache_file.open("w") as fh:
        json.dump(cache, fh, indent=2, sort_keys=True)


def build_query_term(gene: str, extra_keywords: list[str]) -> str:
    keyword_clause = " OR ".join(f'"{kw}"[Title/Abstract]' for kw in extra_keywords)
    return f'{gene}[Title/Abstract] AND ({keyword_clause})'


def _cache_key(gene: str, extra_keywords: list[str]) -> str:
    """Key a result by gene and query vocabulary, invalidating stale counts."""
    vocabulary = json.dumps(extra_keywords, ensure_ascii=True, separators=(",", ":"))
    digest = hashlib.sha256(vocabulary.encode("utf-8")).hexdigest()[:16]
    return f"{gene}:{digest}"


def pubmed_hit_count(
    gene: str,
    extra_keywords: list[str] | None = None,
    top_n: int = config.PUBMED_TOP_HITS,
    api_key: str | None = None,
    *,
    raise_on_error: bool = False,
) -> tuple[int, list[str]]:
    """Query PubMed esearch for ``gene`` and return (hit_count, top_pubmed_ids).

    Returns ``(0, [])`` if the request fails, so a single network issue does
    not abort the whole pipeline run.
    """
    extra_keywords = extra_keywords if extra_keywords is not None else config.PUBMED_CONTEXT_KEYWORDS
    api_key = api_key if api_key is not None else os.environ.get("NCBI_API_KEY")
    term = build_query_term(gene, extra_keywords)

    params = {
        "db": "pubmed",
        "term": term,
        "retmode": "json",
        "retmax": str(top_n),
        "sort": "relevance",
    }
    if api_key:
        params["api_key"] = api_key

    try:
        response = requests.get(
            f"{config.NCBI_EUTILS_BASE_URL}/esearch.fcgi", params=params, timeout=REQUEST_TIMEOUT
        )
        response.raise_for_status()
        data = response.json()
        result = data["esearchresult"]
        count = int(result["count"])
        top_ids = result.get("idlist", [])[:top_n]
        if count < 0 or not isinstance(top_ids, list) or not all(isinstance(x, str) for x in top_ids):
            raise ValueError("Malformed PubMed search results")
    except (requests.RequestException, KeyError, ValueError, TypeError) as exc:
        logger.warning("PubMed lookup failed for gene %s (%s)", gene, type(exc).__name__)
        if raise_on_error:
            raise
        return 0, []
    finally:
        time.sleep(DELAY_WITH_KEY if api_key else DELAY_WITHOUT_KEY)

    return count, top_ids


def get_literature_evidence(
    genes: list[str],
    cache_file: Path = config.PUBMED_CACHE_FILE,
    use_cache: bool = True,
    statuses: dict[str, str] | None = None,
) -> dict[str, tuple[int, list[str]]]:
    """Return ``gene -> (hit_count, top_pubmed_ids)`` for each gene, using a local cache."""
    cache = _load_cache(cache_file) if use_cache else {}
    result: dict[str, tuple[int, list[str]]] = {}
    updated = False

    keywords = config.PUBMED_CONTEXT_KEYWORDS
    for gene in genes:
        cache_key = _cache_key(gene, keywords)
        cached = cache.get(cache_key)
        if isinstance(cached, dict):
            count, top_ids = cached["count"], cached["ids"]
        elif cached and cached[0] > 0:
            count, top_ids = cached
        else:
            # Legacy zeroes may represent failed requests. Verify them again.
            try:
                count, top_ids = pubmed_hit_count(gene, extra_keywords=keywords, raise_on_error=True)
            except (requests.RequestException, KeyError, ValueError, TypeError):
                result[gene] = (0, [])
                if statuses is not None:
                    statuses[gene] = "request_failed"
                continue
            cache[cache_key] = {"count": count, "ids": top_ids}
            updated = True
            logger.info("PubMed: %s -> %d hits", gene, count)
        result[gene] = (count, top_ids)
        if statuses is not None:
            statuses[gene] = "found" if count else "confirmed_zero_hits"

    if use_cache and updated:
        _save_cache(cache_file, cache)

    return result
