"""Bits shared by the experiment scripts: paths, CSV in/out, command line."""

import argparse
import csv
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"
RESULTS = ROOT / "results"
FIGURES.mkdir(exist_ok=True)
RESULTS.mkdir(exist_ok=True)

# so the scripts also work from a plain checkout without `pip install -e .`
sys.path.insert(0, str(ROOT / "src"))

SEED = 2024


def parse_args(description, default_reps):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--reps", type=int, default=default_reps,
                    help=f"replicate populations per condition (default {default_reps})")
    ap.add_argument("--quick", action="store_true",
                    help="use a tenth of the replicates, for a fast look")
    ap.add_argument("--plot-only", action="store_true",
                    help="redraw the figure from the CSV in results/ without simulating")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    if args.quick:
        args.reps = max(20, args.reps // 10)
    return args


def write_csv(name, rows):
    """rows: list of dicts with identical keys."""
    path = RESULTS / name
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})
    return path


def read_csv(name):
    """Returns a list of dicts; numeric-looking fields are converted to float."""
    out = []
    with open(RESULTS / name, newline="") as f:
        for row in csv.DictReader(f):
            conv = {}
            for k, v in row.items():
                try:
                    conv[k] = float(v)
                except ValueError:
                    conv[k] = v
            out.append(conv)
    return out


def column(rows, key):
    import numpy as np
    return np.array([r[key] for r in rows])


class Timer:
    def __init__(self, what):
        self.what = what

    def __enter__(self):
        self.t0 = time.time()
        return self

    def __exit__(self, *exc):
        print(f"{self.what}: {time.time() - self.t0:.0f} s")
