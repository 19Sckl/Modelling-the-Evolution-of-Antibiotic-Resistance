"""Model parameters and the pharmacodynamic (dose-response) function.

Genotypes sit on a line: 0 is the drug-sensitive wild type and each further
step is one more resistance mutation. Every mutation multiplies the MIC by
``mic_fold`` and knocks a fraction ``cost`` off the birth rate.

A small fraction of cells is dormant at any time ("persisters"). Dormant cells
do not divide, do not mutate and are not killed by the drug; they wake up at a
constant rate. Set ``to_dormant=0`` to switch this off.

Concentrations are in multiples of the wild-type MIC and time is in hours
throughout the package.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np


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
    from scipy.optimize import brentq

    b = params.births
    d = params.death

    def advantage(log_c):
        k = params.kill_rate(np.exp(log_c))
        return b[genotype] / b[0] * (d + k[0]) - (d + k[genotype])

    return float(np.exp(brentq(advantage, np.log(1e-6), 0.0)))
