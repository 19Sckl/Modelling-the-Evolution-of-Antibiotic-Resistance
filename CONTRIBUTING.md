# Contributing

Corrections, questions and extensions are welcome. For anything bigger than a
typo, please open an issue first so we can talk about it before you put the
work in.

## Setup

```bash
git clone https://github.com/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance.git
cd Modelling-the-Evolution-of-Antibiotic-Resistance
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest
```

The tests take a few seconds. Two of them are statistical (they compare a
simulated average with a theoretical value); they use fixed seeds, so they
should not fail at random.

## If you change the model

- Add or update a test in `tests/`.
- Re-run the experiments that are affected (`python experiments/NN_name.py`)
  and commit the new CSV in `results/` together with the new figure, so that
  the numbers quoted in the README stay in step with the code.
- If a default parameter changes, update the table in `docs/model.md`.
- `antibiotic_resistance_model.py` is a copy of `src/resevo/` and
  `experiments/` in one file. Please make the same change there, and check that
  `python antibiotic_resistance_model.py --only NN` still gives the same CSV as
  the script in `experiments/`.

## Style

Nothing fancy: PEP 8, lines up to about 100 characters, numpy-style array code
rather than Python loops where it matters for speed. Units are hours and
multiples of the wild-type MIC everywhere, so please keep to that.

## Ideas that would be nice to have

- a second drug, to look at cycling and combination therapy
- resistance on a plasmid (horizontal transfer) rather than only by mutation
- compensatory mutations that remove the cost of resistance
- an immune response, so that the drug does not have to kill the very last cell
- parameter sets fitted to a specific species/drug pair
