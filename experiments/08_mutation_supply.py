"""How the answer depends on population size and mutation rate.

Same experiment as the dose-response curve (constant exposure for 10 days),
repeated for different carrying capacities and mutation rates. What matters
is the mutation supply: how many resistant mutants a population can be
expected to contain when treatment starts.
"""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, Timer, column, parse_args, read_csv, write_csv
from resevo import Constant, Params, simulate
from resevo.plotting import GENOTYPE_COLOURS, panel_label, plain_log_ticks, save, set_style

args = parse_args(__doc__, default_reps=200)
set_style()
CONCS = np.unique(np.round(np.concatenate([2.0 ** np.arange(-1, 6.01, 0.5), [3.5, 4.5, 5.0, 14, 18]]), 3))
CAPACITIES = [1e5, 1e6, 1e7, 1e8, 1e9, 1e10]
MUS = [1e-9, 1e-8, 1e-7, 1e-6]

if not args.plot_only:
    rows = []
    with Timer("mutation supply"):
        variants = [("capacity", K, Params(capacity=K)) for K in CAPACITIES]
        variants += [("mu", mu, Params(mu=mu)) for mu in MUS]
        for i, (what, value, p) in enumerate(variants):
            for j, c in enumerate(CONCS):
                res = simulate(p, Constant(c), 240, n_reps=args.reps, seed=args.seed + 100 * i + j,
                               dt=0.05)
                row = {"varied": what, "value": value, "conc": float(c),
                       "mean_mutants_at_start": float(res.resistant[:, res.t == 0].mean())}
                row.update(res.summary())
                rows.append(row)
    write_csv("mutation_supply.csv", rows)

rows = read_csv("mutation_supply.csv")
base = Params()

fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.7), sharey=True)
panels = [("capacity", CAPACITIES, "population size", plt.cm.viridis_r),
          ("mu", MUS, "mutation rate\nper division", plt.cm.magma_r)]
for ax, (what, values, title, cmap), letter in zip(axes, panels, "AB"):
    for k, v in enumerate(values):
        sub = [r for r in rows if r["varied"] == what and r["value"] == v]
        col = cmap(0.15 + 0.8 * k / (len(values) - 1))
        exponent = int(np.round(np.log10(v)))
        ax.plot(column(sub, "conc"), column(sub, "p_resistant"), "o-", ms=3, color=col,
                label=f"$10^{{{exponent}}}$")
    for g in range(3):
        ax.axvline(base.mics[g], color=GENOTYPE_COLOURS[g], lw=0.8, ls="--", zorder=0)
    ax.set_xscale("log", base=2)
    plain_log_ticks(ax.xaxis)
    ax.set_xticks([0.5, 1, 2, 4, 8, 16, 32, 64])
    ax.set_xlabel("constant concentration (× wild-type MIC)")
    ax.legend(title=title, title_fontsize=8.5, loc="upper right", fontsize=8)
    panel_label(ax, letter, x=-0.1)
axes[0].set_ylabel("fraction ending up resistant")
axes[0].set_ylim(-0.03, 1.03)
fig.tight_layout()
save(fig, FIGURES / "08_mutation_supply.png")
