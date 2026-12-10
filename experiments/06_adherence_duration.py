"""Missed doses and courses that stop early.

Twice-daily dosing (half-life 4 h). Adherence is the probability that each
individual dose is taken. Outcomes are read 5 days after the last scheduled
dose.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Dosing, Params, simulate
from resevo.plotting import OUTCOME_COLOURS, panel_label, save, set_style
from resevo.stats import wilson_interval

args = parse_args(__doc__, default_reps=400)
set_style()
p = Params()
DOSES = [8, 12, 16, 32]
ADHERENCE = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
DAYS = [1, 2, 3, 4, 5, 6, 7, 8, 10, 14]
STANDARD = 16

if not args.plot_only:
    rows = []
    with Timer("adherence"):
        for i, dose in enumerate(DOSES):
            for j, a in enumerate(ADHERENCE):
                reg = Dosing(dose, interval=12, n_doses=14, adherence=a)
                res = simulate(p, reg, 168 + 120, n_reps=args.reps, seed=args.seed + 100 * i + j)
                row = {"dose": float(dose), "adherence": a}
                row.update(res.summary())
                rows.append(row)
    write_csv("adherence.csv", rows)

    rows = []
    with Timer("course length"):
        for j, days in enumerate(DAYS):
            reg = Dosing(STANDARD, interval=12, n_doses=2 * days)
            res = simulate(p, reg, 24 * days + 120, n_reps=args.reps, seed=args.seed + 900 + j)
            row = {"dose": float(STANDARD), "days": float(days)}
            row.update(res.summary())
            rows.append(row)
    write_csv("course_length.csv", rows)

adh = read_csv("adherence.csv")
dur = read_csv("course_length.csv")
order = ("cleared", "sensitive", "resistant")
names = {"cleared": "cleared", "sensitive": "grows back, still sensitive", "resistant": "resistant"}

fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.6))

# A: outcome vs adherence at the standard dose
ax = axes[0]
rows = [r for r in adh if r["dose"] == STANDARD]
x = column(rows, "adherence") * 100
bottom = np.zeros(len(x))
for k in order:
    v = column(rows, f"p_{k}")
    ax.bar(x, v, bottom=bottom, width=7.5, color=OUTCOME_COLOURS[k], label=names[k])
    bottom += v
ax.set_xlabel("doses taken (%)")
ax.set_ylabel("fraction of populations")
ax.set_xticks(x)
ax.set_ylim(0, 1)
ax.set_title(f"peak dose {STANDARD} × MIC, 7 days", fontsize=9.5)

# B: resistance vs adherence for several doses
ax = axes[1]
shades = ["#f4a582", "#d6604d", "#b2182b", "#67001f"]
for dose, col in zip(DOSES, shades):
    rows = [r for r in adh if r["dose"] == dose]
    x = column(rows, "adherence") * 100
    y = column(rows, "p_resistant")
    n = column(rows, "n_reps")
    lo, hi = wilson_interval(y * n, n)
    ax.fill_between(x, lo, hi, color=col, alpha=0.2, lw=0)
    ax.plot(x, y, "o-", color=col, ms=3.5, label=f"{dose} × MIC")
ax.set_xlabel("doses taken (%)")
ax.set_ylabel("fraction ending up resistant")
ax.set_ylim(-0.02, 1)
ax.legend(title="peak dose", title_fontsize=8.5, loc="upper right")

# C: outcome vs length of the course
ax = axes[2]
x = column(dur, "days")
pos = np.arange(len(x))
bottom = np.zeros(len(x))
for k in order:
    v = column(dur, f"p_{k}")
    ax.bar(pos, v, bottom=bottom, width=0.75, color=OUTCOME_COLOURS[k], label=names[k])
    bottom += v
ax.set_xticks(pos)
ax.set_xticklabels([f"{d:g}" for d in x])
ax.set_xlabel("length of course (days)")
ax.set_ylabel("fraction of populations")
ax.set_ylim(0, 1)
ax.set_title(f"peak dose {STANDARD} × MIC, all doses taken", fontsize=9.5)

handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.07))
for ax, letter in zip(axes, "ABC"):
    panel_label(ax, letter, x=-0.2)
fig.tight_layout()
save(fig, FIGURES / "06_adherence_duration.png")
