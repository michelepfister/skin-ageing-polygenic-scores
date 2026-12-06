"""Shared helper functions used across pipeline steps."""
from __future__ import annotations

import hashlib
import logging
import re
from pathlib import Path

import pandas as pd

RSID_PATTERN = re.compile(r"rs\d+")


def get_logger(name: str) -> logging.Logger:
    """Return a module-level logger configured with a simple, readable format."""
    logger = logging.getLogger(name)
    if not logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(
            logging.Formatter("%(asctime)s [%(levelname)s] %(name)s: %(message)s", "%H:%M:%S")
        )
        logger.addHandler(handler)
        logger.setLevel(logging.INFO)
        logger.propagate = False
    return logger


def extract_rsids(text: str) -> list[str]:
    """Extract all rsIDs (e.g. ``rs12345``) found in a free-text field.

    The GWAS Catalog ``SNPS`` column sometimes lists more than one rsID
    (e.g. haplotypes or SNP x SNP interactions). Returns a deduplicated list
    preserving order of first appearance.
    """
    seen: dict[str, None] = {}
    for match in RSID_PATTERN.findall(text or ""):
        seen.setdefault(match, None)
    return list(seen.keys())


def split_genes(gene_field: str) -> list[str]:
    """Split a GWAS Catalog / mapped-gene field into individual gene symbols.

    Handles the separators seen in practice: comma-separated lists
    (``"GSTM2, GSTM1"``) and intergenic ``" - "`` notation
    (``"APOE - APOC1"``).
    """
    if not gene_field:
        return []
    parts = re.split(r"\s*[,;]\s*|\s+-\s+", gene_field.strip())
    return [p for p in (p.strip() for p in parts) if p]


def ensure_parent_dir(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def read_snp_table(source) -> pd.DataFrame:
    """Read candidate annotations verbatim and leave numeric parsing to each stage."""
    return pd.read_csv(source, sep="\t", dtype=str, keep_default_na=False)

def sha256_file(handle) -> str:
    """Hash a binary stream without loading large reference files into memory."""
    digest = hashlib.sha256()
    for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def file_identity(stat) -> tuple[int, ...]:
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
