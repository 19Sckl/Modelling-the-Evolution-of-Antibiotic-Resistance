# Modelling the Evolution of Antibiotic Resistance

[![tests](https://github.com/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance/actions/workflows/tests.yml/badge.svg)](https://github.com/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance/blob/main/notebooks/run_in_colab.ipynb)

A population-genetics simulation of bacteria evolving resistance to an
antibiotic, built to answer one question:

> **How do different antibiotic exposure patterns influence the rate of
> resistance evolution?**

The same drug can be given as a steady low level, a steady high level, peaks
and troughs, a course with missed doses, or a dose that creeps up over time.
This project simulates a bacterial population under each of these and compares
how often, how fast and how far resistance evolves.

![Eight exposure patterns compared](figures/03_scenarios.png)

*Eight exposure patterns. Top strips: drug concentration over time (dashed
lines mark the MIC of each genotype). Bottom: number of bacteria of each
genotype. Bold lines are one typical population, faint lines are fifteen more
runs of the same experiment.*

## Contents

- [Main findings](#main-findings)
- [The model](#the-model)
- [Selected results](#selected-results)
- [Getting started](#getting-started)
- [Using the simulator](#using-the-simulator)
- [What is in the repository](#what-is-in-the-repository)
- [Limitations](#limitations)
- [References](#references)

## Main findings

A short version. The details, with all figures, are in
[docs/results.md](docs/results.md).

1. **There is a worst possible concentration.** Under constant exposure,
   resistance took over in every simulated population between about 0.2 and
   4 times the MIC, fastest (about 12 hours) just under twice the MIC. Above
   4 × MIC, the MIC of the first resistant mutant, every population was
   cleared and none became resistant.
2. **Resistance evolves below the MIC too.** Selection for the mutant starts
   at about 1/20 of the MIC. At a quarter of the MIC it needed almost six
   days, but resistance still took over in every population.
3. **The same amount of drug can cure or select resistance, depending on how
   it is split up.** Many small doses were the worst option. One larger daily
   dose cleared the infection with roughly half to two thirds of the drug.
   Stretching the interval further failed again, because the bacteria
   regrew between doses.
4. **Missed doses and short courses mostly caused relapse, not resistance.**
   With an adequate dose and 40% of doses missed, 59% of infections came
   back, almost all of them still sensitive. Missed doses only pushed up
   resistance when the dose was too low to begin with.
5. **A slowly rising dose is the most reliable way to get high-level
   resistance.** 32 × MIC applied at once killed every population. Reached by
   doubling the dose every 12 hours or slower, it killed none, and the
   survivors had a 64-fold higher MIC. Doubling every 7 hours or faster
   killed all of them again.
6. **Resistance comes in days and goes in months.** Five days of exposure
   raised the MIC 16-fold. Six months after the drug was removed, a fifth of
   the cells were still resistant. Breaks in treatment therefore postponed
   resistance but did not prevent it.

| exposure pattern (10 days, 500 populations each) | cleared | resistant | still sensitive | time to resistance | MIC of survivors |
|---|---:|---:|---:|---:|---:|
| no antibiotic | 0% | 0% | 100% | – | ×1 |
| constant 0.25 × MIC | 0% | 100% | 0% | 5.7 days | ×4 |
| constant 2 × MIC | 0% | 100% | 0% | 13 hours | ×16 |
| constant 8 × MIC | 100% | 0% | 0% | – | – |
| twice daily, adequate dose, 7 days | 100% | 0% | 0% | – | – |
| twice daily, dose too low, 7 days | 6% | 94% | 0% | 21 hours | ×16 |
| twice daily, adequate dose, 40% of doses missed | 41% | 0.4% | 59% | – | ×1 |
| slow ramp to 32 × MIC | 0% | 100% | 0% | 2.8 days | ×64 |

## The model

Some vocabulary first. The **MIC** (minimal inhibitory concentration) of a
strain is the lowest drug concentration at which it can no longer grow. All
concentrations here are given as multiples of the MIC of the sensitive wild
type.

![Model structure](figures/02_model.png)

- **Four genotypes** in a row: the wild type and mutants with one, two or
  three resistance mutations. Each mutation raises the MIC four-fold and costs
  10% of the growth rate.
- **Births and deaths are random events.** Growth slows as the population
  fills up. The antibiotic adds an extra death rate that depends on the
  concentration relative to the genotype's MIC, following the pharmacodynamic
  function that Regoes et al. (2004) fitted to kill curves of *E. coli*.
- **Mutations happen at division**, one step at a time, with probability
  10⁻⁷. Nothing tells them to happen: the mutants that rescue a population
  under treatment were usually there before the first dose.
- **About 0.1% of cells are dormant** at any time. They are not killed by the
  drug and wake up at random, which is why clearing an infection takes days.
- **The drug concentration over time is the input.** It can be constant, a
  series of doses that decay with a half-life, a ramp, on/off, or anything
  else.

Every population starts from 1000 wild-type cells, grows to about 10⁸ without
drug, and is then treated. The simulation is stochastic and each experiment is
repeated a few hundred times, so results are reported as fractions of
populations.

![Pharmacodynamics](figures/01_pharmacodynamics.png)

*A: net growth rate of each genotype against drug concentration. Each curve
crosses zero at its MIC. Between the MICs of the wild type and the first
mutant (orange band) the wild type dies while the mutant grows. B: below the
MIC the mutant already has an advantage once the concentration exceeds about
0.05 × MIC.*

The equations, the parameter table with sources, the algorithm and the checks
against theory are in [docs/model.md](docs/model.md).

## Selected results

### Constant exposure: three bands

![Dose response](figures/04_dose_response.png)

*A: outcome after 10 days of constant exposure. B: how long it took for
resistant cells to become the majority (red) or for the population to die out
(green). C: MIC of the populations that survived. Dashed lines: MICs of the
wild type, first and second mutant. Dotted: minimal selective concentration.*

Too little drug changes nothing within 10 days, enough drug clears the
infection, and everything in between selects resistance. The middle band is
wide: a 20-fold range of concentrations. The fastest selection is not at the
highest concentration in that band but in the middle of it, where the wild
type is killed quickly and the mutant still grows well.

### Same dose, different schedule

![Dosing interval](figures/05_dosing_interval.png)

*A: one total dose given four ways. B: outcome of a 7-day course for each
combination of total dose (x) and schedule (y), 200 populations per cell.*

Reading panel B along a column keeps the amount of drug fixed. At an average
of 2.8 × MIC, every schedule from continuous infusion to 12-hourly dosing ends
in resistance, a single daily dose clears 93% of infections, and a dose every
two days lets the infection grow back. Where exactly the best interval lies depends on the
half-life of the drug ([results, section 8](docs/results.md#8-does-it-depend-on-the-drug)).

### Speed of increase

![Ramp speed](figures/07_ramp_speed.png)

*A: fraction of populations that survive a ramp up to 32 × MIC, against how
long each doubling of the dose takes. B: a ramp that is too fast for the
population. C: a ramp it can follow.*

Each mutant has to become common before the next one can appear in it. A dose
that rises slowly enough gives every step the time it needs. The threshold is
sharp: 4% of populations survive when the dose doubles every 8 hours, 100%
when it doubles every 12 hours.

More in [docs/results.md](docs/results.md): missed doses and course length,
the role of population size and mutation rate, what happens after the drug is
withdrawn, and a check that the conclusions hold for drugs with other
properties.

## Getting started

### In the browser

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance/blob/main/notebooks/run_in_colab.ipynb)

The button opens [`notebooks/run_in_colab.ipynb`](notebooks/run_in_colab.ipynb)
in Google Colab. It downloads the code, runs two of the experiments, and lets
you try your own exposure patterns. Nothing to install; you only need a Google
account.

### On your own computer

Python 3.10 or newer.

```bash
git clone https://github.com/19Sckl/Modelling-the-Evolution-of-Antibiotic-Resistance.git
cd Modelling-the-Evolution-of-Antibiotic-Resistance
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
```

Run the tests (a few seconds):

```bash
pytest
```

Rebuild every figure and every number quoted above (about 15 minutes on a
laptop):

```bash
python experiments/run_all.py
```

Or a single experiment, or a fast low-replicate version:

```bash
python experiments/04_dose_response.py
python experiments/run_all.py --quick       # a tenth of the replicates
python experiments/run_all.py --plot-only   # redraw from results/*.csv
```

All experiments use fixed seeds, so a rerun reproduces the CSV files in
`results/`. (A different numpy version may draw different random numbers, in
which case expect differences within the statistical noise.)

### Everything in one file

If you would rather read or run a single script,
[`antibiotic_resistance_model.py`](antibiotic_resistance_model.py) contains the
whole thing: the model, the simulation, and all eleven experiments with their
figures. It only needs numpy, scipy and matplotlib, so there is nothing to
install from this repository:

```bash
pip install numpy scipy matplotlib
python antibiotic_resistance_model.py              # everything, 15 to 25 minutes
python antibiotic_resistance_model.py --quick      # a tenth of the replicates
python antibiotic_resistance_model.py --only 04 07 # just some of the experiments
python antibiotic_resistance_model.py --list
```

It writes to `output/figures` and `output/results` and gives the same numbers
as the scripts in `experiments/`. It is the same code as in `src/resevo/` and
`experiments/`, put end to end.

## Using the simulator

```python
from resevo import Params, Dosing, simulate

params = Params()                                   # default bacteria and drug
regimen = Dosing(dose=6, interval=12, n_doses=14)   # 6 x MIC, twice a day, one week

result = simulate(params, regimen, t_end=240, n_reps=200, seed=1)
print(result.summary())
```

```
{'n_reps': 200, 'p_cleared': 0.06, 'p_resistant': 0.94, 'p_sensitive': 0.0, ...}
```

Other exposure patterns work the same way:

```python
from resevo import Constant, Ramp, OnOff, Custom

Constant(2.0)                         # steady 2 x MIC
Constant(8.0, stop=72)                # 8 x MIC for three days, then nothing
Dosing(16, interval=12, n_doses=14, adherence=0.6)   # 40% of doses missed at random
Dosing.from_average(4.0, interval=24, duration=168)  # daily doses, average 4 x MIC
Ramp(final_conc=32, doubling_time=12)
OnOff(2.0, on=24, off=24)             # every other day
Custom(lambda t: 3 + 2 * (t % 24 < 6))               # anything you like
```

and so does a different bug or drug:

```python
Params(cost=0.02, mu=1e-9, capacity=1e9, n_mutations=2, mic_fold=8)
```

`result.counts` holds the full trajectories (replicate × time × genotype) if
you want more than the summary. `notebooks/walkthrough.ipynb` goes through
this step by step with plots, and `examples/quickstart.py` is the shortest
script that produces a figure.

## What is in the repository

```
antibiotic_resistance_model.py   the whole project as one script
src/resevo/          the simulator
    model.py           parameters, dose-response function
    regimens.py        exposure patterns
    simulate.py        stochastic simulation (tau-leaping, vectorised over replicates)
    ode.py             deterministic version, used as a check
    stats.py           confidence intervals
    plotting.py        shared figure style
experiments/         one script per figure, plus run_all.py
results/             CSV output of the experiments (the numbers behind the figures)
figures/             the figures
docs/model.md        full model description, parameters, validation
docs/results.md      full results
notebooks/           walkthrough notebook, and one that runs the model on Google Colab
examples/            minimal script
tests/               unit tests
```

## Limitations

This is a model of how selection works under different exposure patterns, not
a tool for choosing doses. The main things it leaves out:

- resistance carried on plasmids and passed between cells (in many real
  pathogens this matters more than mutation);
- the immune system, which means the drug has to do all the work here;
- the bacteria that are not the target of treatment, such as the gut flora,
  where a large part of resistance selection actually takes place;
- spatial structure, biofilms, and parts of the body the drug reaches poorly;
- compensatory mutations, epistasis, and more than one route to resistance;
- a second drug.

The parameters are in a realistic range for a fast-growing bacterium and a
bactericidal drug but are not fitted to a particular species or antibiotic.
[docs/model.md](docs/model.md#9-what-the-model-leaves-out) says a bit more
about each point, and [CONTRIBUTING.md](CONTRIBUTING.md) lists extensions that
would be worth adding.

## References

- Andersson DI, Hughes D (2010). Antibiotic resistance and its cost: is it possible to reverse resistance? *Nat Rev Microbiol* 8:260–271.
- Balaban NQ, Merrin J, Chait R, Kowalik L, Leibler S (2004). Bacterial persistence as a phenotypic switch. *Science* 305:1622–1625.
- Drlica K (2003). The mutant selection window and antimicrobial resistance. *J Antimicrob Chemother* 52:11–17.
- Gillespie DT (2001). Approximate accelerated stochastic simulation of chemically reacting systems. *J Chem Phys* 115:1716–1733.
- Gullberg E, Cao S, Berg OG, Ilbäck C, Sandegren L, Hughes D, Andersson DI (2011). Selection of resistant bacteria at very low antibiotic concentrations. *PLoS Pathog* 7:e1002158.
- Lindsey HA, Gallie J, Taylor S, Kerr B (2013). Evolutionary rescue from extinction is contingent on a lower rate of environmental change. *Nature* 494:463–467.
- Luria SE, Delbrück M (1943). Mutations of bacteria from virus sensitivity to virus resistance. *Genetics* 28:491–511.
- Regoes RR, Wiuff C, Zappala RM, Garner KN, Baquero F, Levin BR (2004). Pharmacodynamic functions: a multiparameter approach to the design of antibiotic treatment regimens. *Antimicrob Agents Chemother* 48:3670–3676.
- Toprak E, Veres A, Michel JB, Chait R, Hartl DL, Kishony R (2012). Evolutionary paths to antibiotic resistance under dynamically sustained drug selection. *Nat Genet* 44:101–105.

## Licence and citation

Released under the [MIT License](LICENSE). If you use the code, please cite it
using the details in [CITATION.cff](CITATION.cff).
