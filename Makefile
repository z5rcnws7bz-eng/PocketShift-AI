PYTHON ?= python3.11
VENV ?= .venv
PY = $(VENV)/bin/python
CLI = $(PY) -m pocketshift.cli

.PHONY: setup data audit case pilot test notebooks
setup:
	$(PYTHON) -m venv $(VENV)
	$(PY) -m pip install -e '.[dev]'

data:
	$(CLI) data

audit: data
	$(CLI) audit

case: data
	$(CLI) case

pilot: audit case
	$(CLI) environment

test:
	$(PY) -m pytest -q

notebooks:
	$(VENV)/bin/jupyter nbconvert --to notebook --execute --ExecutePreprocessor.kernel_name=python3 --ExecutePreprocessor.timeout=180 --output-dir="$(CURDIR)/build/notebooks" notebooks/*.ipynb
