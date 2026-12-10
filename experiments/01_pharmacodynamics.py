"""The dose-response curve of each genotype and the concentration
ranges that follow from it. No simulation needed, this is just the model's
ingredients drawn out."""

import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES
from resevo import Params, minimal_selective_concentration
from resevo.plotting import (GENOTYPE_COLOURS, genotype_label, panel_label,
                             plain_log_ticks, save, set_style)

set_style()
p = Params()
conc = np.logspace(-2, 2.5, 600)
psi = p.net_growth(conc)                     # (len(conc), G)
msc = minimal_selective_concentration(p)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.7), gridspec_kw={"width_ratios": [1.45, 1]})

# --- net growth curves
ax.axhline(0, color="0.3", lw=0.8)
ax.axvspan(msc, 1, color="#f3e3a3", alpha=0.55, lw=0)
ax.axvspan(1, p.mics[1], color="#f0b27a", alpha=0.45, lw=0)
for g in range(p.n_genotypes):
    ax.plot(conc, psi[:, g], color=GENOTYPE_COLOURS[g], label=genotype_label(g))
    ax.plot(p.mics[g], 0, "o", color=GENOTYPE_COLOURS[g], ms=5, zorder=5)
ax.set_xscale("log")
ax.set_xlim(conc[0], conc[-1])
ax.set_ylim(p.psi_min * 1.05, 1.6)
ax.set_xlabel("antibiotic concentration (× wild-type MIC)")
ax.set_ylabel("net growth rate (per hour)")
ax.text(np.sqrt(msc * 1), 1.42, "sub-MIC\nselection", ha="center", va="center", fontsize=8)
ax.text(np.sqrt(p.mics[1]), 1.42, "selection\nwindow", ha="center", va="center", fontsize=8)
ax.annotate("MIC: where a curve\ncrosses zero", xy=(0.93, -0.08), xytext=(0.013, -1.9),
            fontsize=8, arrowprops=dict(arrowstyle="-", color="0.4", lw=0.7))
plain_log_ticks(ax.xaxis)
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0))
panel_label(ax, "A", x=-0.11)

# --- below the MIC: can a rare mutant invade a crowded wild-type population?
# The wild type settles at the density where its births balance its deaths,
# i.e. crowding = (d + kill_0) / b_0. A rare genotype k then grows at
# b_k * crowding - (d + kill_k).
sub = conc[conc <= 1]
kill = p.kill_rate(sub)
crowding = (p.death + kill[:, [0]]) / p.births[0]
invasion = p.births * crowding - (p.death + kill)
ax2.axhline(0, color=GENOTYPE_COLOURS[0])
for g in range(1, p.n_genotypes):
    ax2.plot(sub, invasion[:, g], color=GENOTYPE_COLOURS[g])
ax2.set_xscale("log")
ax2.set_xlim(conc[0], 1)
ax2.set_ylim(-0.05, 0.3)
plain_log_ticks(ax2.xaxis)
ax2.axvline(msc, color="0.4", lw=0.7, ls=":")
ax2.text(msc * 0.88, 0.28, f"minimal selective\nconcentration\n≈ {msc:.2f} × MIC",
         fontsize=8, va="top", ha="right")
ax2.set_xlabel("antibiotic concentration (× wild-type MIC)")
ax2.set_ylabel("growth rate of a rare mutant in a\ncrowded wild-type population (per hour)")
panel_label(ax2, "B", x=-0.2)

fig.tight_layout()
save(fig, FIGURES / "01_pharmacodynamics.png")
print(f"minimal selective concentration: {msc:.3f} x MIC")
