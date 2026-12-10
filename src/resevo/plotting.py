"""Shared plotting style and a few panel-level helpers."""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# wild type in blue, then warmer colours the more resistant a genotype is
GENOTYPE_COLOURS = ["#3b6fb6", "#e3a81c", "#d95f0e", "#8c1d18", "#4a0d2e", "#1b0b1a"]
OUTCOME_COLOURS = {"cleared": "#3a9a7b", "sensitive": "#9bb1cc", "resistant": "#c0392b"}
DRUG_COLOUR = "#555555"


def set_style():
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "font.size": 9.5,
        "axes.titlesize": 10,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "lines.linewidth": 1.6,
        "figure.facecolor": "white",
    })


def genotype_label(k: int, params=None) -> str:
    if k == 0:
        return "wild type"
    name = f"{k} mutation" + ("s" if k > 1 else "")
    if params is not None:
        name += f" (MIC ×{params.mics[k]:g})"
    return name


def panel_label(ax, letter, x=-0.14, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="bottom", ha="left")


def plot_counts(ax, result, rep=0, others=0, floor=0.5, days=True, lw=1.6):
    """Cell numbers per genotype against time, on a log axis.

    ``rep`` is drawn with solid lines; ``others`` further replicates are drawn
    faintly behind it to give an idea of the run-to-run variation.
    """
    t = result.t / 24 if days else result.t
    G = result.params.n_genotypes
    for r in range(1, others + 1):
        j = (rep + r) % result.n_reps
        for g in range(G):
            y = result.counts[j, :, g].astype(float)
            y[y < 1] = np.nan
            ax.plot(t, y, color=GENOTYPE_COLOURS[g], lw=0.5, alpha=0.18, zorder=1)
    for g in range(G):
        y = result.counts[rep, :, g].astype(float)
        y[y < 1] = np.nan
        ax.plot(t, y, color=GENOTYPE_COLOURS[g], lw=lw, zorder=3,
                label=genotype_label(g, result.params))
    ax.set_yscale("log")
    ax.set_ylim(floor, result.params.capacity * 4)
    ax.set_yticks([1, 1e2, 1e4, 1e6, 1e8])
    ax.axvline(0, color="0.6", lw=0.6, ls=":", zorder=0)


def plot_drug(ax, result, rep=0, days=True, mic_lines=True):
    """Thin strip showing the drug concentration over time."""
    t = result.t / 24 if days else result.t
    conc = result.conc if result.conc.ndim == 1 else result.conc[rep]
    ax.fill_between(t, conc, step=None, color=DRUG_COLOUR, alpha=0.25, lw=0)
    ax.plot(t, conc, color=DRUG_COLOUR, lw=0.9)
    if mic_lines:
        for g, mic in enumerate(result.params.mics):
            ax.axhline(mic, color=GENOTYPE_COLOURS[g], lw=0.7, ls="--", alpha=0.8)
    ax.set_yscale("symlog", linthresh=1, linscale=0.6)
    ax.set_ylim(0, max(result.params.mics[-1] * 1.5, conc.max() * 1.3))
    ax.set_yticks([0, 1, 4, 16, 64])
    ax.set_yticklabels(["0", "1", "4", "16", "64"])
    ax.tick_params(labelbottom=False)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.minorticks_off()


def outcome_map(ax, p_cleared, p_sensitive, p_resistant, annotate=True):
    """Heat map in which every cell is a mix of the three outcome colours,
    weighted by how often each outcome occurred. Inputs are 2-D arrays
    (rows, columns). Cells with a mixed result get the percentage of
    resistant outcomes written on them."""
    from matplotlib.colors import to_rgb

    probs = {"cleared": np.asarray(p_cleared), "sensitive": np.asarray(p_sensitive),
             "resistant": np.asarray(p_resistant)}
    img = sum(probs[k][..., None] * np.array(to_rgb(OUTCOME_COLOURS[k])) for k in probs)
    ax.imshow(np.clip(img, 0, 1), aspect="auto", origin="lower")
    n_rows, n_cols = probs["cleared"].shape
    if annotate:
        for i in range(n_rows):
            for j in range(n_cols):
                if max(p[i, j] for p in probs.values()) < 0.85:
                    ax.text(j, i, f"{100 * probs['resistant'][i, j]:.0f}", ha="center",
                            va="center", fontsize=7, color="white")
    ax.set_xticks(np.arange(-0.5, n_cols), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows), minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def outcome_legend_handles(sensitive_label="grows back, still sensitive"):
    from matplotlib.patches import Patch

    return [Patch(color=OUTCOME_COLOURS["resistant"], label="resistant"),
            Patch(color=OUTCOME_COLOURS["sensitive"], label=sensitive_label),
            Patch(color=OUTCOME_COLOURS["cleared"], label="cleared")]


def plain_log_ticks(axis):
    """Write log-axis ticks as 0.1, 1, 10 instead of powers of ten."""
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
