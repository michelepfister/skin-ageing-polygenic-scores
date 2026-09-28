"""Shared pytest fixtures pointing at the small sample files in tests/fixtures/."""
from __future__ import annotations

from pathlib import Path

import pytest

FIXTURES_DIR = Path(__file__).parent / "fixtures"


@pytest.fixture
def gwas_catalog_sample() -> Path:
    return FIXTURES_DIR / "gwas_catalog_sample.tsv"


@pytest.fixture
def rna_tissue_sample() -> Path:
    return FIXTURES_DIR / "rna_tissue_gtex_sample.tsv"


@pytest.fixture
def gtex_eqtl_dir_sample() -> Path:
    return FIXTURES_DIR / "GTEx_eQTL"


@pytest.fixture
def pqtl_dir_sample() -> Path:
    return FIXTURES_DIR / "pQTL"


@pytest.fixture
def reactome_sample() -> Path:
    return FIXTURES_DIR / "Reactome" / "UniProt2Reactome_All_Levels_sample.txt"
