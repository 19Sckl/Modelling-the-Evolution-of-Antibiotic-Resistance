"""Stochastic simulation of the birth-death-mutation process.

The process is advanced with a fixed-step tau-leap: within a small step
``dt`` the number of births of each genotype is Poisson and the number of
deaths is binomial (so counts can never go negative). Many replicate
populations are stepped together as one array, which is what makes the big
parameter sweeps affordable in pure numpy.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .model import Params
from .regimens import Regimen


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
