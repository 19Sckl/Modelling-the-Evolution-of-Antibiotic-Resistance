"""Small statistics helpers used by the experiment scripts."""

from __future__ import annotations

import numpy as np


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
