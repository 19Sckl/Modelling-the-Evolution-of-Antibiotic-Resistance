"""Deterministic (mean-field) version of the model.

Useful as a check on the stochastic code, and for seeing what the stochastic
model adds: the ODE has no extinction and happily carries a millionth of a
cell through a course of treatment, so it cannot say whether an infection is
cleared or whether a rare mutant exists in the first place.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from .model import Params
from .regimens import Regimen


def rhs(t, y, params: Params, regimen: Regimen):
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


def solve(params: Params, regimen: Regimen, t_end: float, *, burn_in: float = 24.0,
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
    sol = solve_ivp(rhs, (-burn_in, t_end), y0, args=(params, regimen), t_eval=t_eval,
                    method="LSODA", rtol=1e-8, atol=1e-10, max_step=max_step)
    return sol.t, sol.y[:G].T + sol.y[G:].T
