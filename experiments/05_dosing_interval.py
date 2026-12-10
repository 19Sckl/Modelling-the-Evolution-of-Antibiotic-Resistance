"""The same amount of drug, delivered in different ways.

Every regimen is a 7-day course. Along one axis the total amount of drug
changes (expressed as the average concentration over the course), along the
other the way it is split up: one continuous infusion, or boluses every
4 to 48 hours. Outcomes are read 5 days after the end of the course, so that
anything that survived has had time to grow back.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, parse_args, read_csv, write_csv
from resevo import Constant, Dosing, Params, simulate
from resevo.plotting import (GENOTYPE_COLOURS, outcome_legend_handles, outcome_map, panel_label,
                             save, set_style)

args = parse_args(__doc__, default_reps=200)
set_style()
p = Params()
COURSE = 168.0
T_END = COURSE + 120.0
INTERVALS = [0, 4, 6, 8, 12, 24, 48]            # 0 = continuous
MEANS = 2.0 ** np.arange(-1, 5.01, 0.5)         # 0.5 ... 32 x MIC


def make(mean, interval):
    if interval == 0:
        return Constant(mean, stop=COURSE)
    return Dosing.from_average(mean, interval, COURSE)


if not args.plot_only:
    rows = []
    with Timer("dosing interval"):
        for i, interval in enumerate(INTERVALS):
            for j, mean in enumerate(MEANS):
                res = simulate(p, make(mean, interval), T_END, n_reps=args.reps,
                               seed=args.seed + 100 * i + j)
                row = {"interval": float(interval), "mean_conc": float(mean)}
                row.update(res.summary())
                rows.append(row)
    write_csv("dosing_interval.csv", rows)

rows = read_csv("dosing_interval.csv")
grid = {(r["interval"], round(r["mean_conc"], 4)): r for r in rows}

fig = plt.figure(figsize=(12.6, 4.3))
gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.5], wspace=0.42)

# A: what the profiles look like for one total dose
ax = fig.add_subplot(gs[0])
t = np.linspace(0, 71.9, 2000)
example_mean = 4.0
styles = {0: ("0.2", "-"), 6: ("#1f7a8c", "-"), 12: ("#7b5ea7", "-"), 24: ("#c2185b", "-")}
for interval, (col, ls) in styles.items():
    reg = make(example_mean, interval)
    lab = "continuous" if interval == 0 else f"every {interval} h"
    ax.plot(t / 24, reg.concentration(t), color=col, ls=ls, lw=1.4, label=lab)
for g in range(3):
    ax.axhline(p.mics[g], color=GENOTYPE_COLOURS[g], lw=0.8, ls="--")
    ax.text(3.04, p.mics[g], ["wild type", "1 mutation", "2 mutations"][g],
            fontsize=7.5, va="center", color=GENOTYPE_COLOURS[g])
ax.text(3.04, 30, "MIC of", fontsize=7.5, va="center", color="0.3")
ax.set_yscale("log", base=2)
ax.set_ylim(0.2, 90)
ax.set_yticks([0.25, 1, 4, 16])
ax.set_yticklabels(["0.25", "1", "4", "16"])
ax.set_xlim(0, 3)
ax.set_xlabel("days (first 3 of 7 shown)")
ax.set_ylabel("concentration (× wild-type MIC)")
ax.set_title(f"same total dose (average {example_mean:g} × MIC)", fontsize=9.5)
ax.legend(loc="upper left", ncol=2, fontsize=8, columnspacing=1.0, handlelength=1.4)
panel_label(ax, "A", x=-0.17)

# B: outcome map. Each cell is coloured by mixing the three outcome colours
# in proportion to how often each outcome happened.
ax = fig.add_subplot(gs[1])
prob = {k: np.array([[grid[(float(i), round(float(m), 4))][f"p_{k}"] for m in MEANS]
                     for i in INTERVALS]) for k in ("cleared", "sensitive", "resistant")}
outcome_map(ax, prob["cleared"], prob["sensitive"], prob["resistant"])
ax.set_xticks(np.arange(0, len(MEANS), 2))
ax.set_xticklabels([f"{m:g}" for m in MEANS[::2]])
ax.set_yticks(range(len(INTERVALS)))
ax.set_yticklabels(["continuous"] + [f"every {i} h" for i in INTERVALS[1:]])
ax.set_xlabel("total dose, as average concentration over the course (× wild-type MIC)")
ax.legend(handles=outcome_legend_handles(), loc="lower center", bbox_to_anchor=(0.5, 1.0),
          ncol=3, fontsize=8.5)
ax.text(1.0, -0.2, "numbers: % of populations ending up resistant (shown where outcomes are mixed)",
        transform=ax.transAxes, ha="right", fontsize=7.5, color="0.35")
panel_label(ax, "B", x=-0.17, y=1.06)

save(fig, FIGURES / "05_dosing_interval.png")
