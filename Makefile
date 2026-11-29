PY ?= uv run python

.PHONY: verify test bench figures

verify:            ## headline checks: SBP, symmetry, skew-symmetry, energy conservation
	$(PY) -m cutcell.verify --json data/verify_results.json

test:              ## numerical validation suite
	$(PY) -m pytest -q

bench:             ## operator / solver cost table -> benchmarks/results.md
	$(PY) benchmarks/bench_operators.py

figures:           ## README figures from data/
	$(PY) tools/make_readme_assets.py
