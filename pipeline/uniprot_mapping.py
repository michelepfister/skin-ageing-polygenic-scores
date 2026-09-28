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


def _load_cache(cache_file: Path) -> dict[str, str | None]:
    if cache_file.exists():
        with cache_file.open() as fh:
            return json.load(fh)
    return {}


def _save_cache(cache_file: Path, cache: dict[str, str | None]) -> None:
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    with cache_file.open("w") as fh:
        json.dump(cache, fh, indent=2, sort_keys=True)


def query_uniprot_accession(gene: str, session: requests.Session | None = None) -> str | None:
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
    except requests.RequestException as exc:
        logger.warning("UniProt lookup failed for gene %s: %s", gene, exc)
        return None

    lines = response.text.strip().splitlines()
    if len(lines) < 2:
        return None
    return lines[1].split("\t")[0] or None


def map_genes_to_uniprot(
    genes: list[str],
    cache_file: Path = config.UNIPROT_CACHE_FILE,
    use_cache: bool = True,
) -> dict[str, str | None]:
    """Map a list of gene symbols to UniProt accessions, using a local cache."""
    cache = _load_cache(cache_file) if use_cache else {}
    session = requests.Session()

    result: dict[str, str | None] = {}
    updated = False
    for gene in genes:
        if gene in cache:
            result[gene] = cache[gene]
            continue
        accession = query_uniprot_accession(gene, session=session)
        result[gene] = accession
        cache[gene] = accession
        updated = True
        logger.info("UniProt mapping: %s -> %s", gene, accession or "not found")

    if use_cache and updated:
        _save_cache(cache_file, cache)

    return result
