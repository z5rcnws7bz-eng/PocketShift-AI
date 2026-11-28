PYTHON ?= python3.11
VENV ?= .venv
PY = $(VENV)/bin/python
CLI = $(PY) -m pocketshift.cli

.PHONY: setup setup-study data audit case pilot test notebooks
setup:
	$(PYTHON) -m venv $(VENV)
	$(PY) -m pip install -e '.[dev]'

setup-study: setup
	$(PY) -m pip install -e '.[dev,study]'
	@if [ "$$($(PY) -c 'import platform; print(platform.system() + "-" + platform.machine())')" = Darwin-arm64 ]; then \
		$(PY) -m pip download --only-binary=:all: --no-deps --platform macosx_11_0_arm64 --dest build/wheels numpy==2.2.6 && \
		wheel_tag=$$($(PY) -c 'import sys; print(sys.implementation.cache_tag.replace("cpython-", "cp"))') && \
		$(PY) -m pip install --no-deps --force-reinstall build/wheels/numpy-2.2.6-$$wheel_tag-$$wheel_tag-macosx_11_0_arm64.whl; \
	fi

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
	OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 $(VENV)/bin/jupyter nbconvert --to notebook --execute --ExecutePreprocessor.kernel_name=python3 --ExecutePreprocessor.timeout=600 --output-dir="$(CURDIR)/build/notebooks" notebooks/*.ipynb
