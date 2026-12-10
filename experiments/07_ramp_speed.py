"""How fast can the dose be raised before the population dies out?

The concentration starts at 1/8 of the MIC and doubles at a fixed pace until
it reaches 32 x MIC, a level that kills every population if applied at once.
Surviving it takes all three mutations, one after the other.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Params, Ramp, simulate
from resevo.plotting import (GENOTYPE_COLOURS, genotype_label, panel_label, plot_counts,
                             plot_drug, save, set_style)
from resevo.stats import wilson_interval

args = parse_args(__doc__, default_reps=300)
set_style()
FINAL = 32.0
DOUBLING = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 20, 24, 36, 48]
MUS = [1e-8, 1e-7, 1e-6]
AFTER = 240.0   # hours at the final concentration before we check for survivors

if not args.plot_only:
    rows = []
    with Timer("ramp speed"):
        for i, mu in enumerate(MUS):
            p = Params(mu=mu)
            for j, h in enumerate(DOUBLING):
                reg = Ramp(FINAL, doubling_time=h)
                res = simulate(p, reg, reg.ramp_duration + AFTER, n_reps=args.reps,
                               seed=args.seed + 100 * i + j, dt=0.05)
                rows.append({"mu": mu, "doubling_time": float(h), "n_reps": args.reps,
                             "p_survived": float(np.mean(~res.cleared))})
    write_csv("ramp_speed.csv", rows)

rows = read_csv("ramp_speed.csv")
p = Params()

fig = plt.figure(figsize=(12.4, 3.9))
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.3)

ax = fig.add_subplot(gs[0])
for mu, col in zip(MUS, ["#9ecae1", "#3b6fb6", "#08306b"]):
    sub = [r for r in rows if r["mu"] == mu]
    x = column(sub, "doubling_time")
    y = column(sub, "p_survived")
    n = column(sub, "n_reps")
    lo, hi = wilson_interval(y * n, n)
    ax.fill_between(x, lo, hi, color=col, alpha=0.2, lw=0)
    exponent = int(np.round(np.log10(mu)))
    ax.plot(x, y, "o-", color=col, ms=3.5, label=f"$10^{{{exponent}}}$")
ax.set_xscale("symlog", linthresh=1, linscale=0.4)
ax.set_xticks([0, 1, 2, 4, 8, 16, 32, 48])
ax.set_xticklabels(["0\n(at once)", "1", "2", "4", "8", "16", "32", "48"])
ax.set_xlim(-0.15, 55)
ax.set_ylim(-0.03, 1.03)
ax.set_xlabel("time for the dose to double (hours)")
ax.set_ylabel(f"fraction of populations that\nsurvive {FINAL:g} × MIC")
ax.legend(title="mutation rate\nper division", title_fontsize=8.5, loc="upper left")
panel_label(ax, "A", x=-0.17)

# two example runs, one either side of the threshold
for col, (h, letter) in enumerate([(4, "B"), (16, "C")], start=1):
    reg = Ramp(FINAL, doubling_time=h)
    res = simulate(p, reg, 216, n_reps=12, seed=args.seed + 7 + h)
    inner = gs[col].subgridspec(2, 1, height_ratios=[1, 3], hspace=0.08)
    ax_d = fig.add_subplot(inner[0])
    ax_n = fig.add_subplot(inner[1], sharex=ax_d)
    plot_drug(ax_d, res)
    plot_counts(ax_n, res, others=8)
    ax_n.set_xlim(-1, 9)
    ax_n.set_xlabel("days")
    ax_d.set_title(f"doubling every {h} h", fontsize=9.5)
    ax_d.set_ylabel("drug", fontsize=8.5)
    ax_n.set_ylabel("cells")
    panel_label(ax_d, letter, x=-0.24, y=1.12)
    if col == 1:
        ax_n.legend(handles=[plt.Line2D([], [], color=GENOTYPE_COLOURS[g], label=genotype_label(g))
                             for g in range(4)], loc="center right", fontsize=7.5, handlelength=1.2)

save(fig, FIGURES / "07_ramp_speed.png")
