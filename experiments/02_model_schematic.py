"""A picture of the model structure."""

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from common import FIGURES
from resevo import Params
from resevo.plotting import GENOTYPE_COLOURS, save, set_style

set_style()
p = Params()

fig, ax = plt.subplots(figsize=(9.2, 3.9))
ax.set_xlim(-0.6, 10.5)
ax.set_ylim(-1.25, 4.6)
ax.axis("off")

xs = [0.9, 3.6, 6.3, 9.0]
y_grow, y_dorm = 3.0, 0.55
w, h = 1.7, 0.95


def box(x, y, text, colour, alpha=1.0, dashed=False):
    patch = FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.14",
                           fc=colour, ec=colour if not dashed else "0.35", alpha=alpha,
                           lw=1.0, ls="--" if dashed else "-")
    ax.add_patch(patch)
    ax.text(x, y, text, ha="center", va="center", fontsize=8.5,
            color="white" if alpha == 1.0 else "0.15")


def arrow(a, b, rad=0.0, colour="0.25", lw=1.1):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=10, lw=lw,
                                 color=colour, connectionstyle=f"arc3,rad={rad}",
                                 shrinkA=2, shrinkB=2))


names = ["wild type", "1 mutation", "2 mutations", "3 mutations"]
for g, x in enumerate(xs):
    col = GENOTYPE_COLOURS[g]
    box(x, y_grow, f"{names[g]}\nMIC ×{p.mics[g]:g}", col)
    box(x, y_dorm, "dormant", col, alpha=0.22, dashed=True)

    # switching between growing and dormant
    arrow((x - 0.25, y_grow - h / 2), (x - 0.25, y_dorm + h / 2))
    arrow((x + 0.25, y_dorm + h / 2), (x + 0.25, y_grow - h / 2))

    # birth (loop on top) and death (arrow out to the upper right)
    arrow((x - 0.45, y_grow + h / 2), (x + 0.1, y_grow + h / 2), rad=-1.6, colour=col)
    ax.text(x - 0.2, y_grow + h / 2 + 0.6, f"birth {p.births[g]:.2f}/h", ha="center",
            fontsize=7.5, color="0.2")
    arrow((x + 0.55, y_grow + h / 2), (x + 1.0, y_grow + h / 2 + 0.55), colour="0.45")
    ax.text(x + 1.03, y_grow + h / 2 + 0.6, "death", fontsize=7.5, color="0.35", va="bottom", ha="center")

for a, b in zip(xs[:-1], xs[1:]):
    arrow((a + w / 2, y_grow + 0.16), (b - w / 2, y_grow + 0.16))
    arrow((b - w / 2, y_grow - 0.16), (a + w / 2, y_grow - 0.16), colour="0.6", lw=0.8)
    ax.text((a + b) / 2, y_grow + 0.27, "μ", ha="center", va="bottom", fontsize=10)
    ax.text((a + b) / 2, y_grow - 0.27, "μ back", ha="center", va="top", fontsize=7, color="0.45")

ax.text(xs[0] - 0.42, (y_grow + y_dorm) / 2, "switch", fontsize=7.5, ha="right", va="center", color="0.3")
ax.text(xs[0] + 0.42, (y_grow + y_dorm) / 2, "wake", fontsize=7.5, ha="left", va="center", color="0.3")

notes = ("birth is slowed by crowding and is 10% lower with every mutation\n"
         "death = background rate + antibiotic kill, set by drug concentration relative to the MIC\n"
         "dormant cells do not divide and are not killed")
ax.text(4.95, -0.72, notes, fontsize=7.8, color="0.25", va="center", ha="center", linespacing=1.5)

save(fig, FIGURES / "02_model.png")
