"""resevo: a small population-genetics simulator for the evolution of
antibiotic resistance under different drug exposure patterns."""

from .model import Params, kill_rate, minimal_selective_concentration
from .regimens import Constant, Custom, Dosing, NoDrug, OnOff, Ramp, Regimen
from .simulate import Result, simulate

__version__ = "0.1.0"

__all__ = [
    "Params", "kill_rate", "minimal_selective_concentration",
    "Regimen", "NoDrug", "Constant", "Dosing", "Ramp", "OnOff", "Custom",
    "Result", "simulate",
]
