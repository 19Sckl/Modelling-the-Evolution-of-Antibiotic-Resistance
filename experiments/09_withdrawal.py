"""Taking the drug away again.

A: populations get 5 days at 2 x MIC (enough for resistance to take over) and
   are then left drug-free for six months, for different costs of resistance.
B: the same concentration given with breaks ("drug holidays").
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Constant, OnOff, Params, simulate
from resevo.plotting import panel_label, save, set_style

args = parse_args(__doc__, default_reps=100)
set_style()
COSTS = [0.05, 0.10, 0.20]
EXPOSURE = 120.0
PATTERNS = [("continuous", Constant(2.0)),
            ("1 day on, 1 day off", OnOff(2.0, on=24, off=24)),
            ("6 h on, 18 h off", OnOff(2.0, on=6, off=18)),
            ("1 day on, 3 days off", OnOff(2.0, on=24, off=72))]

if not args.plot_only:
    rows = []
    with Timer("withdrawal"):
        for i, cost in enumerate(COSTS):
            res = simulate(Params(cost=cost), Constant(2.0, stop=EXPOSURE), 24 * 180,
                           n_reps=args.reps, seed=args.seed + i, dt=0.1, record_every=24)
            mic = np.nanmean(res.mean_log2_mic, axis=0)
            frac = np.nanmean(res.resistant_fraction, axis=0)
            for t, m, f in zip(res.t, mic, frac):
                rows.append({"cost": cost, "t_days": float(t / 24), "mean_log2_mic": float(m),
                             "resistant_fraction": float(f)})
    write_csv("withdrawal.csv", rows)

    rows = []
    with Timer("drug holidays"):
        for i, (name, reg) in enumerate(PATTERNS):
            res = simulate(Params(), reg, 24 * 20, n_reps=args.reps, seed=args.seed + 50 + i,
                           record_every=6)
            mic = np.nanmean(res.mean_log2_mic, axis=0)
            hours_on = np.array([reg.auc(max(t, 0.0)) / 2.0 for t in res.t])
            for t, m, h in zip(res.t, mic, hours_on):
                rows.append({"pattern": name, "t_days": float(t / 24), "mean_log2_mic": float(m),
                             "days_on_drug": float(h / 24)})
    write_csv("drug_holidays.csv", rows)

wd = read_csv("withdrawal.csv")
hol = read_csv("drug_holidays.csv")

fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.6), gridspec_kw={"width_ratios": [1.3, 1, 1]})

ax = axes[0]
ax.axvspan(0, EXPOSURE / 24, color="0.85", lw=0)
ax.text(EXPOSURE / 24 + 2, 22, "← 5 days\n    of drug", fontsize=8, va="center", color="0.3")
for cost, col in zip(COSTS, ["#fdae6b", "#e6550d", "#7f2704"]):
    sub = [r for r in wd if r["cost"] == cost and r["t_days"] >= -1]
    ax.plot(column(sub, "t_days"), 2.0 ** column(sub, "mean_log2_mic"), color=col,
            label=f"{100 * cost:.0f}% per mutation")
ax.set_xlim(-1, 180)
ax.set_xticks(np.arange(0, 181, 30))
ax.set_xlabel("days")
ax.legend(title="cost of resistance", title_fontsize=8.5, loc="upper right")

for ax, xkey, xlabel in [(axes[1], "t_days", "days since start"),
                         (axes[2], "days_on_drug", "days actually spent on drug")]:
    for (name, _), col in zip(PATTERNS, ["0.15", "#1f7a8c", "#7b5ea7", "#c2185b"]):
        sub = [r for r in hol if r["pattern"] == name and r["t_days"] >= 0]
        ax.plot(column(sub, xkey), 2.0 ** column(sub, "mean_log2_mic"), color=col, label=name)
    ax.set_xlabel(xlabel)
axes[1].set_xlim(0, 20)
axes[2].set_xlim(0, 6)
axes[1].legend(loc="lower right", fontsize=8)

for ax, letter in zip(axes, "ABC"):
    ax.set_yscale("log", base=2)
    ax.set_yticks([1, 2, 4, 8, 16])
    ax.set_yticklabels(["1", "2", "4", "8", "16"])
    ax.set_ylim(0.9, 32)
    ax.set_ylabel("average MIC (× wild-type MIC)")
    panel_label(ax, letter, x=-0.2)
fig.tight_layout()
save(fig, FIGURES / "09_withdrawal.png")
