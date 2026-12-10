"""Antibiotic exposure patterns.

A regimen is anything that can tell the simulator the drug concentration at a
given time. ``t = 0`` is the start of treatment; concentrations are zero before
that. Units: hours, and multiples of the wild-type MIC.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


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
