"""Checks on the simulation itself (figure for docs/model.md).

A: the average of many stochastic runs against the deterministic ODE
B: results do not depend on the step size
C: number of resistant mutants present when treatment starts, across
   replicate populations (the Luria-Delbruck "jackpot" distribution)
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from common import FIGURES, Timer, parse_args, write_csv
from resevo import Constant, NoDrug, Params, ode, simulate
from resevo.plotting import GENOTYPE_COLOURS, OUTCOME_COLOURS, genotype_label, panel_label, save, set_style
from resevo.stats import quantiles_ignoring_nan

args = parse_args(__doc__, default_reps=300)
set_style()
p = Params()

fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.7))

# --- A: stochastic mean vs ODE
with Timer("ODE comparison"):
    reg = Constant(0.5)
    res = simulate(p, reg, 192, n_reps=args.reps, seed=args.seed)
    t_ode, n_ode = ode.solve(p, reg, 192)
ax = axes[0]
mean = res.counts.mean(axis=0)
for g in range(3):
    ax.plot(t_ode / 24, n_ode[:, g], color=GENOTYPE_COLOURS[g], lw=1.3, label=genotype_label(g))
    ax.plot(res.t[::8] / 24, mean[::8, g], "o", color=GENOTYPE_COLOURS[g], ms=3.5, mfc="white", mew=1)
ax.plot([], [], "-", color="0.3", label="ODE")
ax.plot([], [], "o", color="0.3", mfc="white", ms=3.5, label=f"mean of {args.reps} runs")
ax.set_yscale("log")
ax.set_ylim(0.01, 1e9)
ax.set_xlim(-1, 8)
ax.set_xlabel("days")
ax.set_ylabel("cells")
ax.set_title("constant 0.5 × MIC", fontsize=9.5)
ax.legend(fontsize=7.5, loc="lower right")

# --- B: step size
dts = [0.2, 0.1, 0.05, 0.02, 0.01]
rows = []
with Timer("step size"):
    for i, dt in enumerate(dts):
        r1 = simulate(p, Constant(0.5), 120, n_reps=args.reps, seed=args.seed + 10 + i, dt=dt,
                      record_every=0.2)
        r2 = simulate(p, Constant(8.0), 240, n_reps=args.reps, seed=args.seed + 20 + i, dt=dt,
                      record_every=0.2)
        ttr = quantiles_ignoring_nan(r1.time_to_resistance())
        tot = r2.total
        t_clear = np.where((tot == 0).any(axis=1), r2.t[(tot == 0).argmax(axis=1)], np.nan)
        tc = quantiles_ignoring_nan(t_clear)
        rows.append({"dt": dt, "ttr_q25": ttr[0], "ttr_q50": ttr[1], "ttr_q75": ttr[2],
                     "tclear_q25": tc[0], "tclear_q50": tc[1], "tclear_q75": tc[2]})
write_csv("validation_step_size.csv", rows)
ax = axes[1]
x = np.array(dts)
for key, col, lab in [("ttr", OUTCOME_COLOURS["resistant"], "time to resistance at 0.5 × MIC"),
                      ("tclear", OUTCOME_COLOURS["cleared"], "time to clearance at 8 × MIC")]:
    med = np.array([r[f"{key}_q50"] for r in rows])
    lo = np.array([r[f"{key}_q25"] for r in rows])
    hi = np.array([r[f"{key}_q75"] for r in rows])
    ax.errorbar(x, med, yerr=[med - lo, hi - med], fmt="o-", color=col, ms=4, capsize=2.5, lw=1.2,
                label=lab)
ax.set_xscale("log")
ax.set_xticks(dts)
ax.set_xticklabels([f"{d:g}" for d in dts])
ax.minorticks_off()
ax.set_ylim(0, 160)
ax.set_xlabel("step size dt (hours)")
ax.set_ylabel("hours (median, interquartile range)")
ax.legend(fontsize=7.5, loc="lower center")

# --- C: mutants at the start of treatment
N_JACKPOT = 20000
with Timer("jackpots"):
    res = simulate(p, NoDrug(), 0.0, n_reps=N_JACKPOT, seed=args.seed + 99, dt=0.05)
m = res.counts[:, -1, 1]
expected = n_ode[np.argmin(np.abs(t_ode)), 1]
ax = axes[2]
width = 6
bins = np.arange(0, 301, width)
ax.hist(np.clip(m, 0, 299), bins=bins, weights=np.full(len(m), 1 / len(m)),
        color=GENOTYPE_COLOURS[1], alpha=0.85, label="simulated populations")
k = np.arange(0, 300)
ax.plot(k + 0.5, stats.poisson.pmf(k, m.mean()) * width, color="0.2", lw=1.2,
        label="Poisson with the same mean")
ax.set_xlim(0, 300)
ax.set_xlabel("resistant mutants present at start of treatment")
ax.set_ylabel(f"fraction of {N_JACKPOT} populations")
ax.text(0.97, 0.5, f"mean {m.mean():.0f} (ODE: {expected:.0f})\nmedian {np.median(m):.0f}\n"
        f"largest {m.max()}", transform=ax.transAxes, ha="right", fontsize=8)
ax.legend(fontsize=7.5, loc="upper right")
ax.annotate("300 or more", xy=(297, 0.002), xytext=(235, 0.12 * ax.get_ylim()[1]), fontsize=7.5,
            arrowprops=dict(arrowstyle="-", lw=0.6, color="0.4"))

for ax, letter in zip(axes, "ABC"):
    panel_label(ax, letter, x=-0.18)
fig.tight_layout()
save(fig, FIGURES / "10_validation.png")
print(f"mutants at t=0: mean {m.mean():.1f} (ODE {expected:.1f}), median {np.median(m):.0f}, "
      f"largest {m.max()}, variance/mean {m.var() / m.mean():.0f}")
