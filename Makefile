PYTHON ?= python3
PYTHON_ED ?= $(PYTHON)
MPI_NP ?= 1
.DEFAULT_GOAL := help
.PHONY: help doctor plan reproduce build check physics numerics smoke docs-check docs clean

help:
	@echo 'Targets: doctor build check physics numerics smoke docs-check docs plan reproduce clean'
	@echo 'Set PYTHON and PYTHON_ED when analysis and QuSpin live in separate environments.'

doctor:
	$(PYTHON) scripts/doctor.py --python-ed "$(PYTHON_ED)"

plan:
	$(PYTHON) reproduce.py --plan

reproduce:
	$(PYTHON) reproduce.py --python-ed "$(PYTHON_ED)" --np $(MPI_NP)

build:
	$(MAKE) -C src/common check
	$(MAKE) -C src/bpqmc build

numerics:
	$(MAKE) -C src/common check

check:
	$(PYTHON) -m unittest discover -s tests/unit -p 'test_*.py' -v
	$(PYTHON) -m unittest discover -s tests/reproduction -p 'test_*.py' -v
	$(PYTHON) scripts/check_docs.py

physics:
	$(MAKE) build
	$(PYTHON_ED) -m unittest discover -s tests/physics -p 'test_*.py' -v

smoke:
	$(MAKE) build
	$(PYTHON) reproduce.py --mode smoke --python-ed "$(PYTHON_ED)" --np $(MPI_NP) --output benchmarks/output/smoke-$(shell date +%Y%m%d-%H%M%S)

docs-check:
	$(PYTHON) scripts/check_docs.py

docs:
	$(PYTHON) scripts/build_docs.py

clean:
	$(MAKE) -C src/common clean
	$(MAKE) -C src/bpqmc clean
