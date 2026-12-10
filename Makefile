.PHONY: install test figures quick clean

install:
	pip install -e ".[dev]"

test:
	pytest

# full run, roughly 20 minutes on a laptop
figures:
	python experiments/run_all.py

# same thing with a tenth of the replicates
quick:
	python experiments/run_all.py --quick

clean:
	rm -rf .pytest_cache src/*.egg-info
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
