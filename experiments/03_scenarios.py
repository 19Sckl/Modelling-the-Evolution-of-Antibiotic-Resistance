"""Eight exposure patterns side by side.

The first figure shows what individual populations do under each pattern;
the second one and results/scenarios.csv summarise many replicates.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Params, simulate
from resevo.plotting import (GENOTYPE_COLOURS, OUTCOME_COLOURS, genotype_label, panel_label,
                             plot_counts, plot_drug, save, set_style)
from scenarios import SCENARIOS, T_END

args = parse_args(__doc__, default_reps=500)
set_style()
p = Params()

# ---------------------------------------------------------------- simulate
if not args.plot_only:
    summary, series = [], []
    examples = {}
    with Timer("scenarios"):
        for i, (key, title, regimen) in enumerate(SCENARIOS):
            res = simulate(p, regimen, T_END, n_reps=args.reps, seed=args.seed + i)
            examples[key] = res
            row = {"scenario": key, "description": title.replace("\n", " ")}
            row.update(res.summary())
            summary.append(row)
            alive = res.total > 0
            for j in range(0, len(res.t), 2):
                series.append({
                    "scenario": key, "t_hours": float(res.t[j]),
                    "mean_log2_mic": float(np.nanmean(res.mean_log2_mic[:, j]))
                    if alive[:, j].any() else np.nan,
                    "frac_alive": float(alive[:, j].mean()),
                    "frac_resistant_majority":
                        float(np.mean(np.nan_to_num(res.resistant_fraction[:, j]) >= 0.5)),
                    "median_total": float(np.median(res.total[:, j])),
                })
    write_csv("scenarios.csv", summary)
    write_csv("scenarios_timeseries.csv", series)

    # -------------------------------------------- figure: example trajectories
    fig = plt.figure(figsize=(12.5, 7.0))
    outer = fig.add_gridspec(2, 4, hspace=0.42, wspace=0.14)
    for i, (key, title, _) in enumerate(SCENARIOS):
        res = examples[key]
        inner = outer[i // 4, i % 4].subgridspec(2, 1, height_ratios=[1, 2.6], hspace=0.08)
        ax_d = fig.add_subplot(inner[0])
        ax_n = fig.add_subplot(inner[1], sharex=ax_d)
        # show a replicate with the most common outcome so the panel is typical
        o = res.outcomes()
        labels, n = np.unique(o, return_counts=True)
        rep = int(np.flatnonzero(o == labels[n.argmax()])[0])
        plot_drug(ax_d, res, rep=rep)
        plot_counts(ax_n, res, rep=rep, others=15)
        ax_d.set_title(title, fontsize=9.5)
        ax_n.set_xlim(-1, T_END / 24)
        ax_n.set_xticks([0, 2, 4, 6, 8, 10])
        if i % 4 == 0:
            ax_d.set_ylabel("drug\n(× MIC)", fontsize=8.5)
            ax_n.set_ylabel("cells")
        else:
            ax_d.tick_params(labelleft=False)
            ax_n.tick_params(labelleft=False)
        if i // 4 == 1:
            ax_n.set_xlabel("days since start of treatment")
    handles = [plt.Line2D([], [], color=GENOTYPE_COLOURS[g], label=genotype_label(g, p))
               for g in range(p.n_genotypes)]
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02))
    save(fig, FIGURES / "03_scenarios.png")

# ---------------------------------------------------------- figure: summary
summary = read_csv("scenarios.csv")
series = read_csv("scenarios_timeseries.csv")
keys = [s[0] for s in SCENARIOS]
short = {
    "none": "no antibiotic", "submic": "constant 0.25×", "window": "constant 2×",
    "high": "constant 8×", "q12_good": "twice daily, adequate", "q12_low": "twice daily, too low",
    "q12_missed": "twice daily, doses missed", "ramp": "slow ramp",
}
line_colours = dict(zip(keys, ["0.55", "#e3a81c", "#d95f0e", "#3a9a7b", "#1f7a8c", "#8c1d18",
                               "#7b5ea7", "#c2185b"]))

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 3.9), gridspec_kw={"width_ratios": [1.25, 1]})

for key in keys:
    rows = [r for r in series if r["scenario"] == key and r["t_hours"] >= 0]
    t = column(rows, "t_hours") / 24
    y = column(rows, "mean_log2_mic")
    alive = column(rows, "frac_alive")
    y = np.where(alive >= 0.05, y, np.nan)   # too few survivors to average over
    ax.plot(t, 2.0 ** y, color=line_colours[key], label=short[key])
    last = np.flatnonzero(~np.isnan(y))[-1]
    if last < len(t) - 1:
        ax.plot(t[last], 2.0 ** y[last], "x", color=line_colours[key], ms=6, mew=1.6)
ax.set_yscale("log", base=2)
ax.set_yticks([1, 2, 4, 8, 16, 32, 64])
ax.set_yticklabels(["1", "2", "4", "8", "16", "32", "64"])
ax.set_ylim(0.85, 90)
ax.set_xlim(0, T_END / 24)
ax.set_xlabel("days since start of treatment")
ax.set_ylabel("average MIC of surviving populations\n(× wild-type MIC)")
ax.legend(loc="upper left", fontsize=7.8, ncol=2, columnspacing=1.0, handlelength=1.4)
ax.text(0.99, 0.07, "× all populations cleared", transform=ax.transAxes, ha="right",
        fontsize=7.8, color="0.3")
panel_label(ax, "A", x=-0.13)

ypos = np.arange(len(keys))[::-1]
left = np.zeros(len(keys))
by_key = {r["scenario"]: r for r in summary}
for outcome in ["cleared", "sensitive", "resistant"]:
    vals = np.array([by_key[k][f"p_{outcome}"] for k in keys])
    ax2.barh(ypos, vals, left=left, color=OUTCOME_COLOURS[outcome], height=0.68,
             label={"cleared": "infection cleared", "sensitive": "survives, still sensitive",
                    "resistant": "survives, resistant"}[outcome])
    left += vals
ax2.set_yticks(ypos)
ax2.set_yticklabels([short[k] for k in keys])
ax2.set_xlim(0, 1)
ax2.set_xlabel("fraction of populations after 10 days")
ax2.legend(loc="lower center", bbox_to_anchor=(0.35, 1.0), ncol=3, fontsize=7.8,
           columnspacing=0.9, handlelength=1.0)
ax2.tick_params(axis="y", length=0)
panel_label(ax2, "B", x=-0.55)

fig.tight_layout()
save(fig, FIGURES / "03_scenario_summary.png")

for r in summary:
    print(f"{r['scenario']:11s} cleared {r['p_cleared']:.2f}  resistant {r['p_resistant']:.2f}  "
          f"sensitive {r['p_sensitive']:.2f}  t_res {r['median_time_to_resistance']}")
