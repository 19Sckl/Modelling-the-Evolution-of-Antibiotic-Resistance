"""Modelling the evolution of antibiotic resistance: the whole project in one file.

Research question: how do different antibiotic exposure patterns influence
the rate of resistance evolution?

This script holds everything that was used to answer it: the model, the
stochastic simulation, and every experiment and figure. It needs numpy, scipy
and matplotlib and nothing else from this repository.

    python antibiotic_resistance_model.py               # everything, 15 to 25 minutes
    python antibiotic_resistance_model.py --quick       # a tenth of the replicates
    python antibiotic_resistance_model.py --only 04 07  # just some experiments
    python antibiotic_resistance_model.py --list        # show what there is

Figures go to output/figures and the numbers behind them to output/results
(next to this file; change with --outdir).

The same code also exists split into modules, in src/resevo/ (the simulator)
and experiments/ (one script per figure). This file is those laid end to end,
for when a single file is easier to read, run or hand in. With the same seed
both give identical numbers.

Contents
    0. Output folders and small utilities
    1. Model parameters and the dose-response function
    2. Exposure patterns (regimens)
    3. Stochastic simulation
    4. Deterministic version (ODE), used as a check
    5. Statistics helpers
    6. Plotting helpers
    7. Experiments
    8. Command line

Units throughout: time in hours, drug concentration in multiples of the MIC
(minimal inhibitory concentration) of the drug-sensitive wild type.
"""

from __future__ import annotations

import argparse
import csv
import time
from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from scipy import stats
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


# ============================================================================
# 0. Output folders and small utilities
# ============================================================================

SEED = 2024

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "output" / "figures"
RESULTS = HERE / "output" / "results"


def set_output_dir(path):
    """Choose where figures and CSV tables are written, and create the folders."""
    global FIGURES, RESULTS
    FIGURES = Path(path) / "figures"
    RESULTS = Path(path) / "results"
    FIGURES.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)


def write_csv(name, rows):
    """Write a list of dicts (all with the same keys) to RESULTS/name."""
    path = RESULTS / name
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})
    return path


def read_csv(name):
    """Read RESULTS/name back as a list of dicts; numbers are converted to float."""
    out = []
    with open(RESULTS / name, newline="") as f:
        for row in csv.DictReader(f):
            conv = {}
            for k, v in row.items():
                try:
                    conv[k] = float(v)
                except ValueError:
                    conv[k] = v
            out.append(conv)
    return out


def column(rows, key):
    return np.array([r[key] for r in rows])


class Timer:
    """Prints how long a block took:  with Timer("dose response"): ..."""

    def __init__(self, what):
        self.what = what

    def __enter__(self):
        self.t0 = time.time()
        return self

    def __exit__(self, *exc):
        print(f"{self.what}: {time.time() - self.t0:.0f} s")


# ============================================================================
# 1. Model parameters and the dose-response function
# ============================================================================
#
# Genotypes sit on a line: 0 is the drug-sensitive wild type and each further
# step is one more resistance mutation. Every mutation multiplies the MIC by
# ``mic_fold`` and knocks a fraction ``cost`` off the birth rate.
#
# A small fraction of cells is dormant at any time ("persisters"). Dormant cells
# do not divide, do not mutate and are not killed by the drug; they wake up at a
# constant rate. Set ``to_dormant=0`` to switch this off.
#
# The effect of the drug on each genotype follows the pharmacodynamic function
# of Regoes et al. (2004), see kill_rate() below.


@dataclass(frozen=True)
class Params:
    n_mutations: int = 3      # resistance steps available beyond the wild type
    mic_fold: float = 4.0     # fold change in MIC per mutation
    cost: float = 0.10        # fraction of birth rate lost per mutation
    birth: float = 1.1        # wild-type birth rate at low density (1/h)
    death: float = 0.1        # drug-independent death rate (1/h)
    psi_min: float = -5.0     # net growth rate at saturating drug (1/h)
    kappa: float = 1.5        # Hill coefficient of the kill curve
    mu: float = 1e-7          # P(gain a resistance step) per division
    mu_back: float = 1e-9     # P(lose a resistance step) per division
    to_dormant: float = 1e-4  # rate at which growing cells switch to dormancy (1/h)
    wake: float = 0.1         # rate at which dormant cells resume growth (1/h)
    capacity: float = 1e8     # density at which births stop
    inoculum: int = 1000      # wild-type cells at the start of the burn-in

    def __post_init__(self):
        if self.n_mutations < 0:
            raise ValueError("n_mutations must be >= 0")
        if not 0 <= self.cost < 1:
            raise ValueError("cost must be in [0, 1)")
        if self.psi_min >= 0:
            raise ValueError("psi_min must be negative (the drug has to kill)")
        if self.psi_max[-1] <= 0:
            raise ValueError(
                "the most resistant genotype cannot grow; lower cost or death"
            )

    @property
    def n_genotypes(self) -> int:
        return self.n_mutations + 1

    @property
    def mics(self) -> np.ndarray:
        """MIC of each genotype, in units of the wild-type MIC."""
        return self.mic_fold ** np.arange(self.n_genotypes, dtype=float)

    @property
    def births(self) -> np.ndarray:
        """Low-density birth rate of each genotype (1/h)."""
        return self.birth * (1 - self.cost) ** np.arange(self.n_genotypes)

    @property
    def psi_max(self) -> np.ndarray:
        """Drug-free net growth rate of each genotype at low density (1/h)."""
        return self.births - self.death

    @property
    def equilibrium_size(self) -> float:
        """Drug-free standing population of a pure wild-type culture
        (growing plus dormant cells)."""
        return self.capacity * (1 - self.death / self.birth)

    @property
    def persister_fraction(self) -> float:
        """Share of the standing drug-free population that is dormant."""
        if self.to_dormant == 0:
            return 0.0
        return self.to_dormant / (self.to_dormant + self.wake)

    def kill_rate(self, conc) -> np.ndarray:
        """Drug-induced death rate of every genotype at concentration ``conc``.

        ``conc`` can be a scalar or an array; the result has one extra trailing
        axis of length ``n_genotypes``.
        """
        conc = np.asarray(conc, dtype=float)[..., None]
        return kill_rate(conc, self.mics, self.psi_max, self.psi_min, self.kappa)

    def net_growth(self, conc) -> np.ndarray:
        """Net growth rate at low density, psi(c), for every genotype."""
        return self.psi_max - self.kill_rate(conc)

    def with_(self, **changes) -> "Params":
        return replace(self, **changes)


def kill_rate(conc, mic, psi_max, psi_min, kappa):
    """Kill rate from the pharmacodynamic function of Regoes et al. (2004).

    The net growth rate is psi(c) = psi_max - kill_rate(c). It equals psi_max
    without drug, crosses zero exactly at c = MIC and levels off at psi_min for
    very high concentrations.
    """
    x = (np.asarray(conc, dtype=float) / mic) ** kappa
    return (psi_max - psi_min) * x / (x - psi_min / psi_max)


def minimal_selective_concentration(params: Params, genotype: int = 1) -> float:
    """Lowest concentration at which ``genotype`` outcompetes the wild type.

    In a crowded population the wild type sets the density, so a mutant gains
    ground when  b_k / b_0 * (d + kill_0(c)) > d + kill_k(c).  Below this
    concentration the cost of resistance outweighs its benefit.
    """
    b = params.births
    d = params.death

    def advantage(log_c):
        k = params.kill_rate(np.exp(log_c))
        return b[genotype] / b[0] * (d + k[0]) - (d + k[genotype])

    return float(np.exp(brentq(advantage, np.log(1e-6), 0.0)))


# ============================================================================
# 2. Exposure patterns (regimens)
# ============================================================================
#
# A regimen is anything that can tell the simulator the drug concentration at a
# given time. ``t = 0`` is the start of treatment; concentrations are zero before
# that.


class Regimen:
    """Base class. Subclasses implement ``concentration``."""

    label = "regimen"

    def concentration(self, t) -> np.ndarray:
        raise NotImplementedError

    def profile(self, t, n_reps: int = 1, rng=None) -> np.ndarray:
        """Concentration on a time grid as used by the simulator.

        Returns shape ``(len(t),)`` when every replicate sees the same drug
        levels, or ``(n_reps, len(t))`` for regimens with their own randomness
        (missed doses).
        """
        return self.concentration(t)

    def auc(self, t_end: float, t_start: float = 0.0, n: int = 20001) -> float:
        """Area under the concentration-time curve (trapezoid rule)."""
        t = np.linspace(t_start, t_end, n)
        c = self.concentration(t)
        return float(np.sum((c[1:] + c[:-1]) * np.diff(t)) / 2)


@dataclass
class NoDrug(Regimen):
    label: str = "no drug"

    def concentration(self, t):
        return np.zeros_like(np.asarray(t, dtype=float))


@dataclass
class Constant(Regimen):
    """A fixed concentration between ``start`` and ``stop`` (e.g. an infusion,
    or drug mixed into the growth medium)."""

    conc: float
    start: float = 0.0
    stop: float = np.inf
    label: str = "constant"

    def concentration(self, t):
        t = np.asarray(t, dtype=float)
        return np.where((t >= self.start) & (t < self.stop), self.conc, 0.0)


@dataclass
class Dosing(Regimen):
    """Repeated bolus doses with first-order elimination.

    Each dose raises the concentration instantly by ``dose`` and the drug then
    decays with the given half-life, so doses stack up if they are given faster
    than they are cleared. ``adherence`` is the probability that any single
    dose is actually taken; below 1 every replicate gets its own random
    pattern of missed doses.
    """

    dose: float
    interval: float = 12.0
    half_life: float = 4.0
    n_doses: int = 14
    adherence: float = 1.0
    label: str = "periodic dosing"

    @classmethod
    def from_average(cls, mean_conc, interval, duration, half_life=4.0, **kw):
        """Dose chosen so that the time-averaged concentration over the course
        equals ``mean_conc``. This makes regimens with different intervals
        comparable: they all deliver the same total amount of drug (AUC)."""
        k = np.log(2) / half_life
        n = int(round(duration / interval))
        return cls(dose=mean_conc * k * interval, interval=interval,
                   half_life=half_life, n_doses=n, **kw)

    @property
    def dose_times(self) -> np.ndarray:
        return self.interval * np.arange(self.n_doses)

    def _kernel(self, t) -> np.ndarray:
        """(n_doses, len(t)) contribution of every dose to every time point."""
        t = np.atleast_1d(np.asarray(t, dtype=float))
        since = t[None, :] - self.dose_times[:, None]
        k = np.log(2) / self.half_life
        return np.where(since >= 0, self.dose * np.exp(-k * np.maximum(since, 0)), 0.0)

    def concentration(self, t, taken=None):
        kern = self._kernel(t)
        if taken is None:
            out = kern.sum(axis=0)
        else:
            out = np.asarray(taken, dtype=float) @ kern
        return out if np.ndim(t) else out[..., 0]

    def profile(self, t, n_reps=1, rng=None):
        if self.adherence >= 1:
            return self.concentration(t)
        rng = np.random.default_rng() if rng is None else rng
        taken = rng.random((n_reps, self.n_doses)) < self.adherence
        return self.concentration(t, taken)


@dataclass
class Ramp(Regimen):
    """Concentration that starts at ``start_conc`` and doubles every
    ``doubling_time`` hours until it reaches ``final_conc``, then stays there.
    ``doubling_time = 0`` jumps straight to the final concentration."""

    final_conc: float
    doubling_time: float
    start_conc: float = 0.125
    label: str = "ramp"

    @property
    def ramp_duration(self) -> float:
        return self.doubling_time * np.log2(self.final_conc / self.start_conc)

    def concentration(self, t):
        t = np.asarray(t, dtype=float)
        if self.doubling_time <= 0:
            return np.where(t >= 0, self.final_conc, 0.0)
        c = self.start_conc * 2.0 ** (np.maximum(t, 0) / self.doubling_time)
        return np.where(t >= 0, np.minimum(c, self.final_conc), 0.0)


@dataclass
class OnOff(Regimen):
    """Drug switched on at ``conc`` for ``on`` hours, off for ``off`` hours,
    repeated ``n_cycles`` times (intermittent or pulsed therapy)."""

    conc: float
    on: float
    off: float
    n_cycles: int = 1000
    label: str = "on/off"

    def concentration(self, t):
        t = np.asarray(t, dtype=float)
        period = self.on + self.off
        phase = np.mod(t, period)
        active = (t >= 0) & (t < period * self.n_cycles) & (phase < self.on)
        return np.where(active, self.conc, 0.0)


@dataclass
class Custom(Regimen):
    """Wrap any function ``f(t) -> concentration``."""

    func: callable
    label: str = "custom"

    def concentration(self, t):
        t = np.asarray(t, dtype=float)
        return np.where(t >= 0, self.func(t), 0.0)


# ============================================================================
# 3. Stochastic simulation
# ============================================================================
#
# The process is advanced with a fixed-step tau-leap: within a small step
# ``dt`` the number of births of each genotype is Poisson and the number of
# deaths is binomial (so counts can never go negative). Many replicate
# populations are stepped together as one array, which is what makes the big
# parameter sweeps affordable in pure numpy.


@dataclass
class Result:
    """Output of :func:`simulate`.

    t       : (T,) recorded times in hours; negative during the burn-in
    counts  : (R, T, G) cells per replicate, time point and genotype
              (growing and dormant together)
    dormant : (R, T, G) the dormant part of ``counts``
    conc    : (T,) or (R, T) drug concentration at the recorded times
    """

    t: np.ndarray
    counts: np.ndarray
    dormant: np.ndarray
    conc: np.ndarray
    params: Params
    regimen: Regimen

    @property
    def n_reps(self) -> int:
        return self.counts.shape[0]

    @property
    def total(self) -> np.ndarray:
        return self.counts.sum(axis=2)

    @property
    def resistant(self) -> np.ndarray:
        """Cells carrying at least one resistance mutation, shape (R, T)."""
        return self.counts[:, :, 1:].sum(axis=2)

    @property
    def resistant_fraction(self) -> np.ndarray:
        """Fraction of the population that is resistant (NaN once extinct)."""
        tot = self.total
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(tot > 0, self.resistant / tot, np.nan)

    @property
    def mean_log2_mic(self) -> np.ndarray:
        """Population-average log2(MIC / wild-type MIC), shape (R, T)."""
        tot = self.total
        w = (self.counts * np.log2(self.params.mics)).sum(axis=2)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(tot > 0, w / tot, np.nan)

    @property
    def cleared(self) -> np.ndarray:
        """True for replicates with no cells left at the end."""
        return self.total[:, -1] == 0

    def time_to_resistance(self, fraction: float = 0.5, min_cells: float = 1e4):
        """First time (since start of treatment) at which resistant cells make
        up at least ``fraction`` of the population *and* number at least
        ``min_cells``. NaN for replicates where that never happens.

        The second condition stops a handful of survivors in a collapsing
        population from being counted as resistance having evolved.
        """
        hit = (self.resistant_fraction >= fraction) & (self.resistant >= min_cells)
        hit &= self.t >= 0
        first = hit.argmax(axis=1)
        return np.where(hit.any(axis=1), self.t[first], np.nan)

    def outcomes(self) -> np.ndarray:
        """Label every replicate by how it ended up:

        ``cleared``   - no bacteria left
        ``resistant`` - population survives and is mostly resistant
        ``sensitive`` - population survives and is still mostly wild type
        """
        out = np.full(self.n_reps, "sensitive", dtype=object)
        frac = np.nan_to_num(self.resistant_fraction[:, -1])
        out[frac >= 0.5] = "resistant"
        out[self.cleared] = "cleared"
        return out

    def summary(self) -> dict:
        """Fraction of replicates per outcome, and how fast resistance came."""
        o = self.outcomes()
        ttr = self.time_to_resistance()
        evolved = ~np.isnan(ttr)
        alive = ~self.cleared
        return {
            "n_reps": self.n_reps,
            "p_cleared": float(np.mean(o == "cleared")),
            "p_resistant": float(np.mean(o == "resistant")),
            "p_sensitive": float(np.mean(o == "sensitive")),
            "p_resistance_seen": float(evolved.mean()),
            "median_time_to_resistance":
                float(np.median(ttr[evolved])) if evolved.any() else np.nan,
            "mean_final_log2_mic":
                float(np.mean(self.mean_log2_mic[alive, -1])) if alive.any() else np.nan,
        }


def simulate(
    params: Params,
    regimen: Regimen,
    t_end: float,
    n_reps: int = 1,
    *,
    burn_in: float = 24.0,
    dt: float = 0.02,
    record_every: float = 1.0,
    seed=None,
    initial=None,
) -> Result:
    """Run ``n_reps`` independent populations under ``regimen``.

    Each population is grown without drug for ``burn_in`` hours from a small
    wild-type inoculum, so that it enters treatment at carrying capacity with
    whatever resistant mutants happened to arise on the way (their number
    varies a lot from one replicate to the next, as in the Luria-Delbruck
    experiment). Treatment starts at t = 0 and runs to ``t_end``.

    ``initial`` overrides the inoculum with explicit starting counts of
    growing cells, shape ``(n_genotypes,)`` or ``(n_reps, n_genotypes)``.
    """
    rng = np.random.default_rng(seed)
    p = params
    G = p.n_genotypes

    n_burn = int(round(burn_in / dt))
    n_steps = n_burn + int(round(t_end / dt))
    stride = max(1, int(round(record_every / dt)))
    t_grid = (np.arange(n_steps + 1) - n_burn) * dt

    # the drug level for a step is read off at its midpoint
    t_mid = t_grid[:-1] + dt / 2
    conc = np.asarray(regimen.profile(t_mid, n_reps, rng), dtype=float)
    conc = np.where(t_mid < 0, 0.0, conc)
    per_rep = conc.ndim == 2          # replicates differ (missed doses)
    if not per_rep:
        p_death_all = -np.expm1(-(p.death + p.kill_rate(conc)) * dt)

    A = np.zeros((n_reps, G), dtype=np.int64)   # growing cells
    D = np.zeros((n_reps, G), dtype=np.int64)   # dormant cells
    A[:] = [p.inoculum] + [0] * (G - 1) if initial is None else initial

    rec = np.arange(0, n_steps + 1, stride)
    counts = np.empty((n_reps, len(rec), G), dtype=np.int64)
    dormant = np.empty_like(counts)
    conc_rec = np.zeros((n_reps, len(rec))) if per_rep else np.zeros(len(rec))
    counts[:, 0], dormant[:, 0] = A + D, D
    k = 1

    birth_dt = p.births * dt
    p_sleep = -np.expm1(-p.to_dormant * dt)
    p_wake = -np.expm1(-p.wake * dt)

    for i in range(n_steps):
        total = (A + D).sum(axis=1, keepdims=True)
        crowding = np.clip(1.0 - total / p.capacity, 0.0, None)
        born = rng.poisson(birth_dt * crowding * A)

        if per_rep:
            p_death = -np.expm1(-(p.death + p.kill_rate(conc[:, i])) * dt)
        else:
            p_death = p_death_all[i]
        died = rng.binomial(A, p_death)

        # a newborn keeps its parent's genotype, gains a step or loses one
        if G > 1:
            up = rng.binomial(born[:, :-1], p.mu)
            born[:, :-1] -= up
            down = rng.binomial(born[:, 1:], p.mu_back)
            born[:, 1:] += up - down
            born[:, :-1] += down

        A += born - died

        if p.to_dormant > 0:
            woke = rng.binomial(D, p_wake)
            slept = rng.binomial(A, p_sleep)
            A += woke - slept
            D += slept - woke

        if (i + 1) % stride == 0:
            counts[:, k], dormant[:, k] = A + D, D
            conc_rec[..., k] = conc[..., i]
            k += 1

    return Result(t=t_grid[rec], counts=counts, dormant=dormant, conc=conc_rec,
                  params=p, regimen=regimen)


# ============================================================================
# 4. Deterministic version (ODE), used as a check
# ============================================================================
#
# Useful as a check on the stochastic code, and for seeing what the stochastic
# model adds: the ODE has no extinction and happily carries a millionth of a
# cell through a course of treatment, so it cannot say whether an infection is
# cleared or whether a rare mutant exists in the first place.


def ode_rhs(t, y, params: Params, regimen: Regimen):
    """Right-hand side. ``y`` holds growing cells per genotype followed by
    dormant cells per genotype."""
    p = params
    G = p.n_genotypes
    y = np.maximum(y, 0.0)
    a, d = y[:G], y[G:]
    c = float(regimen.concentration(t)) if t >= 0 else 0.0
    crowding = max(0.0, 1.0 - y.sum() / p.capacity)
    born = p.births * crowding * a

    gain = born.copy()
    if G > 1:
        up = p.mu * born[:-1]
        down = p.mu_back * born[1:]
        gain[:-1] += down - up
        gain[1:] += up - down

    da = gain - (p.death + p.kill_rate(c)) * a - p.to_dormant * a + p.wake * d
    dd = p.to_dormant * a - p.wake * d
    return np.concatenate([da, dd])


def ode_solve(params: Params, regimen: Regimen, t_end: float, *, burn_in: float = 24.0,
              n_points: int = 1000, initial=None, max_step: float = 0.05):
    """Integrate the ODE from the start of the burn-in to ``t_end``.

    Returns ``(t, n)`` where ``n[:, g]`` is the number of cells of genotype
    ``g`` (growing plus dormant).
    """
    G = params.n_genotypes
    y0 = np.zeros(2 * G)
    if initial is None:
        y0[0] = params.inoculum
    else:
        y0[:G] = initial
    t_eval = np.linspace(-burn_in, t_end, n_points)
    # max_step stops the solver from stepping straight over a bolus dose
    sol = solve_ivp(ode_rhs, (-burn_in, t_end), y0, args=(params, regimen), t_eval=t_eval,
                    method="LSODA", rtol=1e-8, atol=1e-10, max_step=max_step)
    return sol.t, sol.y[:G].T + sol.y[G:].T


# ============================================================================
# 5. Statistics helpers
# ============================================================================


def wilson_interval(k, n, z: float = 1.96):
    """Wilson score interval for a binomial proportion k/n.

    Behaves sensibly at 0 and 1, where the usual +-1.96*SE interval collapses
    to zero width. Returns (low, high) arrays.
    """
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)


def quantiles_ignoring_nan(x, q=(0.25, 0.5, 0.75)):
    """Quantiles of the non-NaN entries; NaNs if there are none."""
    x = np.asarray(x, dtype=float)
    x = x[~np.isnan(x)]
    if x.size == 0:
        return np.full(len(q), np.nan)
    return np.quantile(x, q)


# ============================================================================
# 6. Plotting helpers
# ============================================================================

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
    return [Patch(color=OUTCOME_COLOURS["resistant"], label="resistant"),
            Patch(color=OUTCOME_COLOURS["sensitive"], label=sensitive_label),
            Patch(color=OUTCOME_COLOURS["cleared"], label="cleared")]


def plain_log_ticks(axis):
    """Write log-axis ticks as 0.1, 1, 10 instead of powers of ten."""
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)


# ============================================================================
# 7. Experiments
# ============================================================================
#
# One function per experiment. Each takes ``args`` with three fields:
#   args.reps       replicate populations per condition
#   args.seed       base seed for the random number generator
#   args.plot_only  skip the simulation and redraw from the saved CSV
# and writes a CSV table to RESULTS and a figure to FIGURES.

# The named exposure patterns that are compared head to head in experiment 03.
T_END = 240.0  # hours of follow-up (10 days)

# (short key, title used in figures, regimen)
SCENARIOS = [
    ("none", "no antibiotic", NoDrug()),
    ("submic", "constant, 0.25 × MIC", Constant(0.25)),
    ("window", "constant, 2 × MIC", Constant(2.0)),
    ("high", "constant, 8 × MIC", Constant(8.0)),
    ("q12_good", "twice daily for 7 days,\nadequate dose", Dosing(16, interval=12, n_doses=14)),
    ("q12_low", "twice daily for 7 days,\ndose too low", Dosing(6, interval=12, n_doses=14)),
    ("q12_missed", "adequate dose,\n40% of doses missed",
     Dosing(16, interval=12, n_doses=14, adherence=0.6)),
    ("ramp", "slow ramp: dose doubles\nevery 24 h up to 32 × MIC", Ramp(32, doubling_time=24)),
]


def exp01_pharmacodynamics(args):
    """The dose-response curve of each genotype.

    Also marks the concentration ranges that follow from it. No simulation
    needed, this is just the model's ingredients drawn out.
    """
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


def exp02_model_schematic(args):
    """A picture of the model structure."""
    p = Params()

    fig, ax = plt.subplots(figsize=(9.2, 3.9))
    ax.set_xlim(-0.6, 10.5)
    ax.set_ylim(-1.25, 4.6)
    ax.axis("off")

    xs = [0.9, 3.6, 6.3, 9.0]
    y_grow, y_dorm = 3.0, 0.55
    w, h = 1.7, 0.95

    def box(x, y, text, colour, alpha=1.0, dashed=False):
        patch = FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                               boxstyle="round,pad=0.02,rounding_size=0.14", fc=colour, ec=colour if not dashed else "0.35", alpha=alpha,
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
        ax.text(x + 1.03, y_grow + h / 2 + 0.6, "death", fontsize=7.5, color="0.35",
                va="bottom", ha="center")

    for a, b in zip(xs[:-1], xs[1:]):
        arrow((a + w / 2, y_grow + 0.16), (b - w / 2, y_grow + 0.16))
        arrow((b - w / 2, y_grow - 0.16), (a + w / 2, y_grow - 0.16), colour="0.6", lw=0.8)
        ax.text((a + b) / 2, y_grow + 0.27, "μ", ha="center", va="bottom", fontsize=10)
        ax.text((a + b) / 2, y_grow - 0.27, "μ back", ha="center", va="top", fontsize=7, color="0.45")

    y_mid = (y_grow + y_dorm) / 2
    ax.text(xs[0] - 0.42, y_mid, "switch", fontsize=7.5, ha="right", va="center", color="0.3")
    ax.text(xs[0] + 0.42, y_mid, "wake", fontsize=7.5, ha="left", va="center", color="0.3")

    notes = ("birth is slowed by crowding and is 10% lower with every mutation\n"
             "death = background rate + antibiotic kill, "
             "set by drug concentration relative to the MIC\n"
             "dormant cells do not divide and are not killed")
    ax.text(4.95, -0.72, notes, fontsize=7.8, color="0.25", va="center", ha="center", linespacing=1.5)

    save(fig, FIGURES / "02_model.png")


def exp03_scenarios(args):
    """Eight exposure patterns side by side.

    The first figure shows what individual populations do under each pattern;
    the second one and results/scenarios.csv summarise many replicates.
    """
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


def exp04_dose_response(args):
    """Constant exposure at different concentrations.

    For each concentration, many replicate populations are exposed for 10 days.
    We record how each one ends up and how long resistance takes to appear.
    """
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


def exp05_dosing_interval(args):
    """The same amount of drug, delivered in different ways.

    Every regimen is a 7-day course. Along one axis the total amount of drug
    changes (expressed as the average concentration over the course), along the
    other the way it is split up: one continuous infusion, or boluses every
    4 to 48 hours. Outcomes are read 5 days after the end of the course, so that
    anything that survived has had time to grow back.
    """
    p = Params()
    COURSE = 168.0
    T_END = COURSE + 120.0
    INTERVALS = [0, 4, 6, 8, 12, 24, 48]            # 0 = continuous
    MEANS = 2.0 ** np.arange(-1, 5.01, 0.5)         # 0.5 ... 32 x MIC

    def make(mean, interval):
        if interval == 0:
            return Constant(mean, stop=COURSE)
        return Dosing.from_average(mean, interval, COURSE)

    if not args.plot_only:
        rows = []
        with Timer("dosing interval"):
            for i, interval in enumerate(INTERVALS):
                for j, mean in enumerate(MEANS):
                    res = simulate(p, make(mean, interval), T_END, n_reps=args.reps,
                                   seed=args.seed + 100 * i + j)
                    row = {"interval": float(interval), "mean_conc": float(mean)}
                    row.update(res.summary())
                    rows.append(row)
        write_csv("dosing_interval.csv", rows)

    rows = read_csv("dosing_interval.csv")
    grid = {(r["interval"], round(r["mean_conc"], 4)): r for r in rows}

    fig = plt.figure(figsize=(12.6, 4.3))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.5], wspace=0.42)

    # A: what the profiles look like for one total dose
    ax = fig.add_subplot(gs[0])
    t = np.linspace(0, 71.9, 2000)
    example_mean = 4.0
    styles = {0: ("0.2", "-"), 6: ("#1f7a8c", "-"), 12: ("#7b5ea7", "-"), 24: ("#c2185b", "-")}
    for interval, (col, ls) in styles.items():
        reg = make(example_mean, interval)
        lab = "continuous" if interval == 0 else f"every {interval} h"
        ax.plot(t / 24, reg.concentration(t), color=col, ls=ls, lw=1.4, label=lab)
    for g in range(3):
        ax.axhline(p.mics[g], color=GENOTYPE_COLOURS[g], lw=0.8, ls="--")
        ax.text(3.04, p.mics[g], ["wild type", "1 mutation", "2 mutations"][g],
                fontsize=7.5, va="center", color=GENOTYPE_COLOURS[g])
    ax.text(3.04, 30, "MIC of", fontsize=7.5, va="center", color="0.3")
    ax.set_yscale("log", base=2)
    ax.set_ylim(0.2, 90)
    ax.set_yticks([0.25, 1, 4, 16])
    ax.set_yticklabels(["0.25", "1", "4", "16"])
    ax.set_xlim(0, 3)
    ax.set_xlabel("days (first 3 of 7 shown)")
    ax.set_ylabel("concentration (× wild-type MIC)")
    ax.set_title(f"same total dose (average {example_mean:g} × MIC)", fontsize=9.5)
    ax.legend(loc="upper left", ncol=2, fontsize=8, columnspacing=1.0, handlelength=1.4)
    panel_label(ax, "A", x=-0.17)

    # B: outcome map. Each cell is coloured by mixing the three outcome colours
    # in proportion to how often each outcome happened.
    ax = fig.add_subplot(gs[1])
    prob = {k: np.array([[grid[(float(i), round(float(m), 4))][f"p_{k}"] for m in MEANS]
                         for i in INTERVALS]) for k in ("cleared", "sensitive", "resistant")}
    outcome_map(ax, prob["cleared"], prob["sensitive"], prob["resistant"])
    ax.set_xticks(np.arange(0, len(MEANS), 2))
    ax.set_xticklabels([f"{m:g}" for m in MEANS[::2]])
    ax.set_yticks(range(len(INTERVALS)))
    ax.set_yticklabels(["continuous"] + [f"every {i} h" for i in INTERVALS[1:]])
    ax.set_xlabel("total dose, as average concentration over the course (× wild-type MIC)")
    ax.legend(handles=outcome_legend_handles(), loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=3, fontsize=8.5)
    ax.text(1.0, -0.2, "numbers: % of populations ending up resistant (shown where outcomes are mixed)",
            transform=ax.transAxes, ha="right", fontsize=7.5, color="0.35")
    panel_label(ax, "B", x=-0.17, y=1.06)

    save(fig, FIGURES / "05_dosing_interval.png")


def exp06_adherence_duration(args):
    """Missed doses and courses that stop early.

    Twice-daily dosing (half-life 4 h). Adherence is the probability that each
    individual dose is taken. Outcomes are read 5 days after the last scheduled
    dose.
    """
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


def exp07_ramp_speed(args):
    """How fast can the dose be raised before the population dies out?

    The concentration starts at 1/8 of the MIC and doubles at a fixed pace until
    it reaches 32 x MIC, a level that kills every population if applied at once.
    Surviving it takes all three mutations, one after the other.
    """
    FINAL = 32.0
    DOUBLING = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 20, 24, 36, 48]
    MUS = [1e-8, 1e-7, 1e-6]
    AFTER = 240.0   # hours at the final concentration before we check for survivors

    if not args.plot_only:
        rows = []
        with Timer("ramp speed"):
            for i, mu in enumerate(MUS):
                p = Params(mu=mu)
                for j, h in enumerate(DOUBLING):
                    reg = Ramp(FINAL, doubling_time=h)
                    res = simulate(p, reg, reg.ramp_duration + AFTER, n_reps=args.reps,
                                   seed=args.seed + 100 * i + j, dt=0.05)
                    rows.append({"mu": mu, "doubling_time": float(h), "n_reps": args.reps,
                                 "p_survived": float(np.mean(~res.cleared))})
        write_csv("ramp_speed.csv", rows)

    rows = read_csv("ramp_speed.csv")
    p = Params()

    fig = plt.figure(figsize=(12.4, 3.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1], wspace=0.3)

    ax = fig.add_subplot(gs[0])
    for mu, col in zip(MUS, ["#9ecae1", "#3b6fb6", "#08306b"]):
        sub = [r for r in rows if r["mu"] == mu]
        x = column(sub, "doubling_time")
        y = column(sub, "p_survived")
        n = column(sub, "n_reps")
        lo, hi = wilson_interval(y * n, n)
        ax.fill_between(x, lo, hi, color=col, alpha=0.2, lw=0)
        exponent = int(np.round(np.log10(mu)))
        ax.plot(x, y, "o-", color=col, ms=3.5, label=f"$10^{{{exponent}}}$")
    ax.set_xscale("symlog", linthresh=1, linscale=0.4)
    ax.set_xticks([0, 1, 2, 4, 8, 16, 32, 48])
    ax.set_xticklabels(["0\n(at once)", "1", "2", "4", "8", "16", "32", "48"])
    ax.set_xlim(-0.15, 55)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("time for the dose to double (hours)")
    ax.set_ylabel(f"fraction of populations that\nsurvive {FINAL:g} × MIC")
    ax.legend(title="mutation rate\nper division", title_fontsize=8.5, loc="upper left")
    panel_label(ax, "A", x=-0.17)

    # two example runs, one either side of the threshold
    for col, (h, letter) in enumerate([(4, "B"), (16, "C")], start=1):
        reg = Ramp(FINAL, doubling_time=h)
        res = simulate(p, reg, 216, n_reps=12, seed=args.seed + 7 + h)
        inner = gs[col].subgridspec(2, 1, height_ratios=[1, 3], hspace=0.08)
        ax_d = fig.add_subplot(inner[0])
        ax_n = fig.add_subplot(inner[1], sharex=ax_d)
        plot_drug(ax_d, res)
        plot_counts(ax_n, res, others=8)
        ax_n.set_xlim(-1, 9)
        ax_n.set_xlabel("days")
        ax_d.set_title(f"doubling every {h} h", fontsize=9.5)
        ax_d.set_ylabel("drug", fontsize=8.5)
        ax_n.set_ylabel("cells")
        panel_label(ax_d, letter, x=-0.24, y=1.12)
        if col == 1:
            ax_n.legend(handles=[plt.Line2D([], [], color=GENOTYPE_COLOURS[g], label=genotype_label(g))
                                 for g in range(4)], loc="center right", fontsize=7.5, handlelength=1.2)

    save(fig, FIGURES / "07_ramp_speed.png")


def exp08_mutation_supply(args):
    """How the answer depends on population size and mutation rate.

    Same experiment as the dose-response curve (constant exposure for 10 days),
    repeated for different carrying capacities and mutation rates. What matters
    is the mutation supply: how many resistant mutants a population can be
    expected to contain when treatment starts.
    """
    CONCS = np.unique(np.round(np.concatenate([2.0 ** np.arange(-1, 6.01, 0.5),
                                               [3.5, 4.5, 5.0, 14, 18]]), 3))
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


def exp09_withdrawal(args):
    """Taking the drug away again.

    A: populations get 5 days at 2 x MIC (enough for resistance to take over) and
       are then left drug-free for six months, for different costs of resistance.
    B: the same concentration given with breaks ("drug holidays").
    """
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


def exp10_validation(args):
    """Checks on the simulation itself.

    A: the average of many stochastic runs against the deterministic ODE
    B: results do not depend on the step size
    C: number of resistant mutants present when treatment starts, across
       replicate populations (the Luria-Delbruck "jackpot" distribution)
    """
    p = Params()

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.7))

    # --- A: stochastic mean vs ODE
    with Timer("ODE comparison"):
        reg = Constant(0.5)
        res = simulate(p, reg, 192, n_reps=args.reps, seed=args.seed)
        t_ode, n_ode = ode_solve(p, reg, 192)
    ax = axes[0]
    mean = res.counts.mean(axis=0)
    for g in range(3):
        ax.plot(t_ode / 24, n_ode[:, g], color=GENOTYPE_COLOURS[g], lw=1.3, label=genotype_label(g))
        ax.plot(res.t[::8] / 24, mean[::8, g], "o", color=GENOTYPE_COLOURS[g], ms=3.5,
                mfc="white", mew=1)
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


def exp11_robustness(args):
    """Does the dosing-interval result depend on the kind of drug?

    The outcome map of experiment 05 on a coarser grid, repeated for a drug whose
    killing saturates just above the MIC and for drugs that are eliminated
    faster or slower than the default.
    """
    COURSE = 168.0
    INTERVALS = [0, 6, 12, 24, 48]
    MEANS = [1, 1.5, 2, 3, 4, 6, 8, 12, 16]
    VARIANTS = [
        ("default", "default\n(half-life 4 h)", Params(), 4.0),
        ("saturating", "killing saturates early\n(κ = 3, ψmin = −1.5/h)",
         Params(kappa=3.0, psi_min=-1.5), 4.0),
        ("short", "half-life 1 h", Params(), 1.0),
        ("long", "half-life 12 h", Params(), 12.0),
    ]

    if not args.plot_only:
        rows = []
        with Timer("robustness"):
            for v, (key, _, p, half_life) in enumerate(VARIANTS):
                for i, interval in enumerate(INTERVALS):
                    for j, mean in enumerate(MEANS):
                        if interval == 0:
                            reg = Constant(mean, stop=COURSE)
                        else:
                            reg = Dosing.from_average(mean, interval, COURSE, half_life=half_life)
                        res = simulate(p, reg, COURSE + 120, n_reps=args.reps, dt=0.05,
                                       seed=args.seed + 1000 * v + 100 * i + j)
                        row = {"variant": key, "interval": float(interval), "mean_conc": float(mean)}
                        row.update(res.summary())
                        rows.append(row)
        write_csv("robustness.csv", rows)

    rows = read_csv("robustness.csv")
    fig, axes = plt.subplots(1, 4, figsize=(12.6, 3.0), sharey=True)
    for ax, (key, title, _, _) in zip(axes, VARIANTS):
        sub = {(r["interval"], r["mean_conc"]): r for r in rows if r["variant"] == key}
        prob = {k: np.array([[sub[(float(i), float(m))][f"p_{k}"] for m in MEANS] for i in INTERVALS])
                for k in ("cleared", "sensitive", "resistant")}
        outcome_map(ax, prob["cleared"], prob["sensitive"], prob["resistant"])
        ax.set_title(title, fontsize=9)
        ax.set_xticks(range(len(MEANS)))
        ax.set_xticklabels([f"{m:g}" for m in MEANS], fontsize=7.5)
        ax.set_xlabel("average concentration (× MIC)", fontsize=8.5)
    axes[0].set_yticks(range(len(INTERVALS)))
    axes[0].set_yticklabels(["continuous"] + [f"every {i} h" for i in INTERVALS[1:]])
    fig.legend(handles=outcome_legend_handles(), loc="lower center", ncol=3,
               bbox_to_anchor=(0.5, -0.13))
    fig.tight_layout()
    save(fig, FIGURES / "11_robustness.png")


# ============================================================================
# 8. Command line
# ============================================================================

# (key, function, replicate populations per condition in the full run)
EXPERIMENTS = [
    ("01", exp01_pharmacodynamics, None),
    ("02", exp02_model_schematic, None),
    ("03", exp03_scenarios, 500),
    ("04", exp04_dose_response, 300),
    ("05", exp05_dosing_interval, 200),
    ("06", exp06_adherence_duration, 400),
    ("07", exp07_ramp_speed, 300),
    ("08", exp08_mutation_supply, 200),
    ("09", exp09_withdrawal, 100),
    ("10", exp10_validation, 300),
    ("11", exp11_robustness, 100),
]


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Simulate the evolution of antibiotic resistance under different "
                    "exposure patterns and draw all figures.")
    ap.add_argument("--only", nargs="+", metavar="NN",
                    help="run only these experiments, e.g. --only 04 07")
    ap.add_argument("--quick", action="store_true",
                    help="use a tenth of the replicates, for a fast look")
    ap.add_argument("--reps", type=int,
                    help="replicate populations per condition (overrides the defaults)")
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--plot-only", action="store_true",
                    help="redraw figures from the CSV files of an earlier run")
    ap.add_argument("--outdir", default=str(HERE / "output"),
                    help="folder for figures/ and results/ (default: output/ next to this file)")
    ap.add_argument("--list", action="store_true", help="list the experiments and exit")
    opts = ap.parse_args(argv)

    if opts.list:
        for key, func, reps in EXPERIMENTS:
            first_line = func.__doc__.strip().splitlines()[0]
            print(f"{key}  {first_line}" + (f"  [{reps} replicates]" if reps else ""))
        return

    known = [key for key, _, _ in EXPERIMENTS]
    wanted = known if opts.only is None else [k.zfill(2) for k in opts.only]
    unknown = sorted(set(wanted) - set(known))
    if unknown:
        ap.error(f"no such experiment: {', '.join(unknown)} (choose from {' '.join(known)})")

    set_output_dir(opts.outdir)
    set_style()
    start = time.time()
    for key, func, default_reps in EXPERIMENTS:
        if key not in wanted:
            continue
        reps = opts.reps or default_reps or 0
        if opts.quick and opts.reps is None:
            reps = max(20, reps // 10)
        print(f"\n== {func.__name__}", flush=True)
        try:
            func(argparse.Namespace(reps=reps, seed=opts.seed, plot_only=opts.plot_only))
        except FileNotFoundError as err:
            if not opts.plot_only:
                raise
            raise SystemExit(f"{err}\n--plot-only needs the CSV files of an earlier run "
                             f"in {RESULTS}") from None
    print(f"\ndone in {(time.time() - start) / 60:.1f} min, output in {Path(opts.outdir)}")


if __name__ == "__main__":
    main()
