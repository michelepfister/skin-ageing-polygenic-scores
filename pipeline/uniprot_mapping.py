"""Helper for mapping gene symbols to canonical human UniProt accessions.

Used by Step 2.4b (Reactome pathway evidence) to translate SNP-associated
gene symbols into the UniProt identifiers used as keys in the
``UniProt2Reactome_All_Levels.txt`` mapping file.

Results are cached to a local JSON file (see ``pipeline.config.UNIPROT_CACHE_FILE``)
so that repeated pipeline runs do not repeatedly hit the UniProt REST API.
"""
from __future__ import annotations

import json
from pathlib import Path

import requests

from pipeline import config
from pipeline.utils import get_logger

logger = get_logger(__name__)

REQUEST_TIMEOUT = 30


def _load_cache(cache_file: Path) -> dict:
    if cache_file.exists():
        with cache_file.open() as fh:
            return json.load(fh)
    return {}


def _save_cache(cache_file: Path, cache: dict) -> None:
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    with cache_file.open("w") as fh:
        json.dump(cache, fh, indent=2, sort_keys=True)


def query_uniprot_accession(
    gene: str, session: requests.Session | None = None, *, raise_on_error: bool = False,
) -> str | None:
    """Query the UniProt REST API for the reviewed human accession of ``gene``.

    Returns ``None`` if no reviewed human entry is found or the request fails.
    """
    session = session or requests
    query = f"gene:{gene} AND organism_id:9606 AND reviewed:true"
    try:
        response = session.get(
            config.UNIPROT_REST_URL,
            params={"query": query, "fields": "accession", "format": "tsv"},
            timeout=REQUEST_TIMEOUT,
        )
        response.raise_for_status()
        lines = response.text.strip().splitlines()
        if not lines or lines[0].split("\t")[0] != "Entry":
            raise ValueError("Malformed UniProt accession response")
        if len(lines) == 1:
            return None
        accession = lines[1].split("\t")[0]
        if not accession:
            raise ValueError("Missing UniProt accession")
        return accession
    except (requests.RequestException, ValueError) as exc:
        logger.warning("UniProt lookup failed for gene %s (%s)", gene, type(exc).__name__)
        if raise_on_error:
            raise
        return None


def map_genes_to_uniprot(
    genes: list[str],
    cache_file: Path = config.UNIPROT_CACHE_FILE,
    use_cache: bool = True,
    statuses: dict[str, str] | None = None,
) -> dict[str, str | None]:
    """Map a list of gene symbols to UniProt accessions, using a local cache."""
    cache = _load_cache(cache_file) if use_cache else {}
    session = requests.Session()

    result: dict[str, str | None] = {}
    updated = False
    for gene in genes:
        cached = cache.get(gene)
        if isinstance(cached, dict):
            accession = cached["accession"]
        elif cached:
            accession = cached
        else:
            # Legacy nulls may represent failed requests. Verify them again.
            try:
                accession = query_uniprot_accession(gene, session=session, raise_on_error=True)
            except (requests.RequestException, ValueError):
                result[gene] = None
                if statuses is not None:
                    statuses[gene] = "request_failed"
                continue
            cache[gene] = {"accession": accession}
            updated = True
            logger.info("UniProt mapping: %s -> %s", gene, accession or "not found")
        result[gene] = accession
        if statuses is not None:
            statuses[gene] = "found" if accession else "confirmed_no_mapping"

    if use_cache and updated:
        _save_cache(cache_file, cache)

    return result
