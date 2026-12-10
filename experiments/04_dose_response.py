"""Constant exposure at different concentrations.

For each concentration, many replicate populations are exposed for 10 days.
We record how each one ends up and how long resistance takes to appear.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Constant, Params, minimal_selective_concentration, simulate
from resevo.plotting import (GENOTYPE_COLOURS, OUTCOME_COLOURS, panel_label, plain_log_ticks,
                             save, set_style)
from resevo.stats import quantiles_ignoring_nan

args = parse_args(__doc__, default_reps=300)
set_style()
p = Params()
T_END = 240.0

if not args.plot_only:
    # log-spaced grid plus extra points around the first-step mutant's MIC,
    # where the outcome flips
    concs = np.unique(np.round(np.concatenate([
        np.logspace(np.log10(0.02), np.log10(64), 28),
        [3.0, 3.5, 3.8, 4.0, 4.2, 4.5, 5.0],
    ]), 4))
    rows = []
    with Timer("dose response"):
        for i, c in enumerate(concs):
            res = simulate(p, Constant(c), T_END, n_reps=args.reps, seed=args.seed + i)
            row = {"conc": float(c)}
            row.update(res.summary())
            q = quantiles_ignoring_nan(res.time_to_resistance())
            row.update(ttr_q25=q[0], ttr_q50=q[1], ttr_q75=q[2])
            tot = res.total
            t_clear = np.where((tot == 0).any(axis=1), res.t[(tot == 0).argmax(axis=1)], np.nan)
            q = quantiles_ignoring_nan(t_clear)
            row.update(tclear_q25=q[0], tclear_q50=q[1], tclear_q75=q[2])
            rows.append(row)
    write_csv("dose_response.csv", rows)

rows = read_csv("dose_response.csv")
c = column(rows, "conc")
msc = minimal_selective_concentration(p)

fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.6))

# A: outcome probabilities
ax = axes[0]
stack = [column(rows, "p_sensitive"), column(rows, "p_resistant"), column(rows, "p_cleared")]
ax.stackplot(c, stack, colors=[OUTCOME_COLOURS[k] for k in ("sensitive", "resistant", "cleared")],
             labels=["still sensitive", "resistant", "cleared"], lw=0)
ax.set_ylim(0, 1)
ax.set_ylabel("fraction of populations after 10 days")
ax.text(0.035, 0.5, "still\nsensitive", ha="center", va="center", fontsize=8.5)
ax.text(0.6, 0.5, "resistant", ha="center", va="center", fontsize=8.5, color="white")
ax.text(17, 0.5, "cleared", ha="center", va="center", fontsize=8.5, color="white")

# B: how quickly
ax = axes[1]
ok = ~np.isnan(column(rows, "ttr_q50")) & (column(rows, "p_resistance_seen") >= 0.5)
ax.fill_between(c[ok], column(rows, "ttr_q25")[ok] / 24, column(rows, "ttr_q75")[ok] / 24,
                color=OUTCOME_COLOURS["resistant"], alpha=0.25, lw=0)
ax.plot(c[ok], column(rows, "ttr_q50")[ok] / 24, "o-", color=OUTCOME_COLOURS["resistant"], ms=3,
        label="until resistant cells\nare the majority")
ok = ~np.isnan(column(rows, "tclear_q50")) & (column(rows, "p_cleared") >= 0.5)
ax.fill_between(c[ok], column(rows, "tclear_q25")[ok] / 24, column(rows, "tclear_q75")[ok] / 24,
                color=OUTCOME_COLOURS["cleared"], alpha=0.25, lw=0)
ax.plot(c[ok], column(rows, "tclear_q50")[ok] / 24, "o-", color=OUTCOME_COLOURS["cleared"], ms=3,
        label="until the last cell\nis gone")
ax.set_ylim(0, 10)
ax.set_ylabel("days (median, interquartile range)")
ax.legend(loc="upper center", fontsize=8)

# C: how far
ax = axes[2]
ax.plot(c, 2.0 ** column(rows, "mean_final_log2_mic"), "o-", color="0.2", ms=3)
ax.set_yscale("log", base=2)
ax.set_yticks([1, 4, 16, 64])
ax.set_yticklabels(["1", "4", "16", "64"])
ax.set_ylim(0.8, 100)
ax.set_ylabel("MIC of survivors after 10 days\n(× wild-type MIC)")

for ax, letter in zip(axes, "ABC"):
    ax.set_xscale("log")
    ax.set_xlim(c.min(), c.max())
    plain_log_ticks(ax.xaxis)
    ax.set_xlabel("constant concentration (× wild-type MIC)")
    for g, mic in enumerate(p.mics[:3]):
        ax.axvline(mic, color=GENOTYPE_COLOURS[g] if letter != "A" else "white", lw=0.8, ls="--")
    ax.axvline(msc, color="0.35" if letter != "A" else "white", lw=0.8, ls=":")
    panel_label(ax, letter, x=-0.2)

fig.tight_layout()
save(fig, FIGURES / "04_dose_response.png")
