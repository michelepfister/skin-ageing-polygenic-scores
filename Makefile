.PHONY: venv install install-dev test lint run clean

PYTHON ?= python3
VENV_DIR ?= .venv
VENV_PYTHON := $(VENV_DIR)/bin/python

venv:
	$(PYTHON) -m venv $(VENV_DIR)
	$(VENV_PYTHON) -m pip install --upgrade pip

install: venv
	$(VENV_PYTHON) -m pip install -r requirements.txt

install-dev: venv
	$(VENV_PYTHON) -m pip install -r requirements-dev.txt

test:
	$(VENV_PYTHON) -m pytest

lint:
	$(VENV_PYTHON) -m ruff check .

run:
	$(VENV_PYTHON) run_pipeline.py

clean:
	rm -rf $(VENV_DIR) .pytest_cache .ruff_cache .cache
	find . -type d -name __pycache__ -exec rm -rf {} +
