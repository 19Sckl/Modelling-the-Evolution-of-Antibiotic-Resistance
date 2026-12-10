"""The named exposure patterns that are compared head to head."""

from resevo import Constant, Dosing, NoDrug, Ramp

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
