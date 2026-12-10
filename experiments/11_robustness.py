"""Does the dosing-interval result depend on the kind of drug?

The outcome map of 05_dosing_interval.py on a coarser grid, repeated for a drug whose
killing saturates just above the MIC and for drugs that are eliminated
faster or slower than the default.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, parse_args, read_csv, write_csv
from resevo import Constant, Dosing, Params, simulate
from resevo.plotting import outcome_legend_handles, outcome_map, save, set_style

args = parse_args(__doc__, default_reps=100)
set_style()
COURSE = 168.0
INTERVALS = [0, 6, 12, 24, 48]
MEANS = [1, 1.5, 2, 3, 4, 6, 8, 12, 16]
VARIANTS = [
    ("default", "default\n(half-life 4 h)", Params(), 4.0),
    ("saturating", "killing saturates early\n(κ = 3, ψmin = −1.5/h)",
     Params(kappa=3.0, psi_min=-1.5), 4.0),
    ("short", "half-life 1 h", Params(), 1.0),
    ("long", "half-life 12 h", Params(), 12.0),
]

if not args.plot_only:
    rows = []
    with Timer("robustness"):
        for v, (key, _, p, half_life) in enumerate(VARIANTS):
            for i, interval in enumerate(INTERVALS):
                for j, mean in enumerate(MEANS):
                    if interval == 0:
                        reg = Constant(mean, stop=COURSE)
                    else:
                        reg = Dosing.from_average(mean, interval, COURSE, half_life=half_life)
                    res = simulate(p, reg, COURSE + 120, n_reps=args.reps, dt=0.05,
                                   seed=args.seed + 1000 * v + 100 * i + j)
                    row = {"variant": key, "interval": float(interval), "mean_conc": float(mean)}
                    row.update(res.summary())
                    rows.append(row)
    write_csv("robustness.csv", rows)

rows = read_csv("robustness.csv")
fig, axes = plt.subplots(1, 4, figsize=(12.6, 3.0), sharey=True)
for ax, (key, title, _, _) in zip(axes, VARIANTS):
    sub = {(r["interval"], r["mean_conc"]): r for r in rows if r["variant"] == key}
    prob = {k: np.array([[sub[(float(i), float(m))][f"p_{k}"] for m in MEANS] for i in INTERVALS])
            for k in ("cleared", "sensitive", "resistant")}
    outcome_map(ax, prob["cleared"], prob["sensitive"], prob["resistant"])
    ax.set_title(title, fontsize=9)
    ax.set_xticks(range(len(MEANS)))
    ax.set_xticklabels([f"{m:g}" for m in MEANS], fontsize=7.5)
    ax.set_xlabel("average concentration (× MIC)", fontsize=8.5)
axes[0].set_yticks(range(len(INTERVALS)))
axes[0].set_yticklabels(["continuous"] + [f"every {i} h" for i in INTERVALS[1:]])
fig.legend(handles=outcome_legend_handles(), loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.13))
fig.tight_layout()
save(fig, FIGURES / "11_robustness.png")
