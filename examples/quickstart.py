"""Smallest useful example: one regimen, a few replicates, one plot.

    python examples/quickstart.py
"""

import matplotlib.pyplot as plt

from resevo import Dosing, Params, simulate
from resevo.plotting import plot_counts, plot_drug, set_style

set_style()
params = Params()

# 6 x MIC twice a day for a week: enough to knock back the wild type,
# not enough to hold down the first resistant mutant
regimen = Dosing(dose=6, interval=12, half_life=4, n_doses=14)
result = simulate(params, regimen, t_end=240, n_reps=20, seed=1)

print(result.summary())

fig, (top, bottom) = plt.subplots(2, 1, figsize=(6, 4.5), sharex=True,
                                  gridspec_kw={"height_ratios": [1, 3]})
plot_drug(top, result)
plot_counts(bottom, result, rep=0, others=10)
top.set_ylabel("drug (× MIC)")
bottom.set_ylabel("cells")
bottom.set_xlabel("days since start of treatment")
bottom.legend(fontsize=7, loc="center right")
fig.savefig("quickstart.png")
print("wrote quickstart.png")
