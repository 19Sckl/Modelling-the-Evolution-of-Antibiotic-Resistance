# Results

All numbers on this page come from the CSV files in `results/`, which are
written by the scripts in `experiments/`. Each section names the script that
produced it. Unless stated otherwise the parameters are the defaults listed in
[model.md](model.md): 9 × 10⁷ bacteria at the start of treatment, four
genotypes with MICs of 1, 4, 16 and 64 times that of the wild type, and a
10% growth cost per mutation.

Three outcomes are distinguished for each simulated population:

- **cleared**: no cells left;
- **resistant**: bacteria are still there and most of them carry at least one
  resistance mutation;
- **sensitive**: bacteria are still there (or have grown back) and are still
  mostly wild type.

"Time to resistance" is the time from the first dose until resistant cells are
the majority of the population and number at least 10⁴.

Contents:

1. [Eight exposure patterns side by side](#1-eight-exposure-patterns-side-by-side)
2. [How much drug: constant exposure](#2-how-much-drug-constant-exposure)
3. [The same dose split differently](#3-the-same-dose-split-differently)
4. [Missed doses and short courses](#4-missed-doses-and-short-courses)
5. [How fast the dose goes up](#5-how-fast-the-dose-goes-up)
6. [Population size and mutation rate](#6-population-size-and-mutation-rate)
7. [Stopping the drug](#7-stopping-the-drug)
8. [Does it depend on the drug?](#8-does-it-depend-on-the-drug)
9. [Summary](#9-summary)

## 1. Eight exposure patterns side by side

`experiments/03_scenarios.py`, 500 populations per pattern, followed for 10 days.

![scenarios](../figures/03_scenarios.png)

*Top strip of each panel: drug concentration, with the MIC of each genotype as
a dashed line in that genotype's colour. Bottom: cell numbers. The bold lines
are one typical population, the faint lines fifteen others.*

| exposure pattern | cleared | resistant | still sensitive | time to resistance (median) | MIC of survivors |
|---|---:|---:|---:|---:|---:|
| no antibiotic | 0% | 0% | 100% | – | ×1 |
| constant 0.25 × MIC | 0% | 100% | 0% | 5.7 days | ×4 |
| constant 2 × MIC | 0% | 100% | 0% | 13 hours | ×16 |
| constant 8 × MIC | 100% | 0% | 0% | – | – |
| twice daily, peak 16 × MIC, 7 days | 100% | 0% | 0% | – | – |
| twice daily, peak 6 × MIC, 7 days | 6% | 94% | 0% | 21 hours | ×16 |
| twice daily, peak 16 × MIC, 40% of doses missed | 41% | 0.4% | 59% | – | ×1 |
| slow ramp to 32 × MIC (doubling every 24 h) | 0% | 100% | 0% | 2.8 days | ×64 |

Some things worth pointing out in the panels:

- Without drug, a few dozen single mutants are always present. They are held
  at low frequency by their growth cost and replaced by new mutation.
- At 2 × MIC the wild type collapses within hours and the mutants that were
  already there fill the space in about half a day. It does not stop at the
  first mutant: with MIC 4 it is still slowed by a concentration of 2, so the
  double mutant takes over a few days later.
- At 8 × MIC neither the wild type nor the first mutant can grow. The long
  straight tail is the dormant sub-population waking up and being killed; it
  is what makes clearance take five days instead of five hours.
- The slow ramp is the only pattern that produces the triple mutant, and it
  produces it in every population.

![scenario summary](../figures/03_scenario_summary.png)

*A: average MIC of the surviving populations over time (geometric mean).
B: how the 500 populations ended up.*

## 2. How much drug: constant exposure

`experiments/04_dose_response.py`, 300 populations at each of 35
concentrations, 10 days of exposure.

![dose response](../figures/04_dose_response.png)

*Dashed lines: MICs of the wild type, first and second mutant. Dotted line:
minimal selective concentration (0.05 × MIC).*

The outcome falls into three bands (panel A).

**Below about 0.15 × MIC** populations still look sensitive after 10 days.
That does not mean nothing is happening: above the minimal selective
concentration of 0.05 × MIC the mutant has an advantage, but it is so small
that 10 days are not enough for a few dozen mutants to overtake 10⁸ wild-type
cells.

**From 0.2 to 4 × MIC** every population ends up resistant. How quickly
depends strongly on the concentration (panel B): 7 days at 0.22 × MIC, under
2 days at 0.5 × MIC, and a minimum of about **12 hours near 1.8 × MIC**. Closer
to 4 × MIC it slows down again because the first mutant itself is close to its
MIC and can barely grow.

**Above 4 × MIC**, the MIC of the first mutant, every population is cleared.
Clearance takes a median of about 115 hours and this hardly changes between
4.2 and 64 × MIC: once the growing cells are dead, the time is set by the
dormant cells, and more drug does not wake them any faster.

The switch at 4 × MIC is abrupt. At 3.5 × MIC 96% of populations become
resistant, at 3.8 × MIC 84%, at exactly 4 × MIC 30%, and at 4.2 × MIC none.

Panel C shows how far resistance goes. Sub-MIC exposure selects the first
mutant. Anything between 1 and 4 × MIC drives the population on to the second
mutant (MIC ×16) within the 10 days. So the concentrations that select
resistance fastest also select the most of it.

This reproduces two ideas from the literature in one curve: the mutant
selection window between the MIC of the wild type and that of its least
susceptible single-step mutant (Drlica 2003), and selection far below the MIC
(Gullberg et al. 2011).

## 3. The same dose split differently

`experiments/05_dosing_interval.py`, 200 populations per cell. Every regimen
is a 7-day course; the outcome is read 5 days after the course ends.

![dosing interval](../figures/05_dosing_interval.png)

*A: four ways of delivering the same total amount of drug (first 3 days
shown). B: outcome for each combination of total dose and dosing interval.*

The x-axis of panel B is the total amount of drug, written as the average
concentration over the course. Moving up a column keeps the total constant and
only changes how it is divided.

- With a **continuous infusion** the result is the same as in section 2:
  resistance up to 4 × MIC, clearance above.
- **Small frequent doses** (every 4 to 8 hours) are, if anything, slightly
  worse than a continuous infusion. At an average of 4 × MIC a continuous
  infusion still clears 70% of populations, dosing every 6 hours clears 4%.
  The peaks are not high enough to do extra damage and the troughs dip back
  into the selection window.
- **Once-daily dosing** clears with less drug: 93% of populations at an
  average of 2.8 × MIC and 99% at 4 × MIC, where the more frequent schedules
  need 5.7 × MIC. The daily peak (about 12 to 17 × MIC) is high enough to kill
  the first mutant as well.
- **Every 48 hours fails at every dose.** With a 4-hour half-life the drug is
  gone for more than a day between doses, and whatever wakes up from dormancy
  in that time regrows. Except at the lowest doses, what comes back is still
  sensitive.

So for a fixed amount of drug there is a best interval: as long as possible,
to get high peaks, but not so long that the concentration spends many hours
below the wild-type MIC.

## 4. Missed doses and short courses

`experiments/06_adherence_duration.py`, 400 populations per condition. Twice
daily dosing; each scheduled dose is taken with a fixed probability.

![adherence and duration](../figures/06_adherence_duration.png)

*A: outcome against the share of doses taken, for a peak dose of 16 × MIC.
B: fraction ending up resistant, for four dose sizes (shaded: 95% confidence
interval). C: outcome against the length of the course when all doses are
taken.*

With an adequate dose (peak 16 × MIC), missing doses makes treatment fail but
hardly ever makes the bacteria resistant. At 60% adherence only 42% of
populations are cleared, yet none of the 400 became resistant; even at 30%
adherence it is 2.5%. The same holds for stopping early (panel C): courses of
3 days or less never clear, 5 days clear 82%, 6 days 99%, and in all of the
failures the bacteria that grow back are sensitive.

The reason is in what survives. The first doses kill the growing wild type
and all pre-existing mutants. What is left is dormant wild-type cells. If the
drug then goes away, those regrow, and a regrowing wild-type population is in
the same position as the original infection.

The picture changes when the dose is marginal to begin with. At a peak of
8 × MIC about half the populations become resistant even with perfect
adherence, and that rises to 82% at 50% adherence (panel B). Missed doses make
a bad regimen worse; they do not turn a good one into a resistance problem.

A caveat that matters here: the model only contains the infection being
treated. In a patient, most selection for resistance happens in the bystander
bacteria of the gut and skin, and that depends on total exposure, which the
model does not capture. So this result says nothing about whether shorter
courses are better or worse overall.

## 5. How fast the dose goes up

`experiments/07_ramp_speed.py`, 300 populations per point. The concentration
starts at 1/8 × MIC and doubles at a fixed pace up to 32 × MIC, then stays
there for 10 days.

![ramp speed](../figures/07_ramp_speed.png)

*A: fraction of populations still alive at the end, against the doubling time
of the dose, for three mutation rates. B, C: example runs on either side of
the threshold.*

Applied at once, 32 × MIC kills every population: surviving it needs all three
mutations, and no cell has them. Approached slowly enough it kills none. The
transition is sharp. With the default mutation rate, 0% of populations survive
a doubling time of 7 hours, 4% survive 8 hours, 25% survive 9 hours, 70%
survive 10 hours and 100% survive 12 hours or more.

Panels B and C show why. Each new mutant can only arise in numbers once the
previous one has become common. In C the dose rises slowly enough that each
genotype has time to sweep before the concentration passes its MIC, and the
population climbs the staircase. In B the first mutant starts to grow, but
the concentration passes 4 × MIC before it has produced a double mutant.

A tenfold higher mutation rate moves the threshold from about 10 hours to
about 6.5 hours, a tenfold lower one to about 14 hours. The mutation rate
changes how long each step takes, not whether the staircase exists.

This is evolutionary rescue depending on the rate of environmental change, as
shown experimentally for *E. coli* and rifampicin by Lindsey et al. (2013), and
it is the principle behind the morbidostat of Toprak et al. (2012), which
keeps raising the dose just fast enough to maintain selection.

## 6. Population size and mutation rate

`experiments/08_mutation_supply.py`, 200 populations per point, constant
exposure for 10 days.

![mutation supply](../figures/08_mutation_supply.png)

*Fraction of populations ending up resistant against concentration, for
different population sizes (A) and mutation rates (B). Dashed lines: MICs of
the wild type, first and second mutant.*

Inside the selection window, the outcome is decided by whether a resistant
mutant is present when treatment starts. A population of 10⁸ carries about 65
single mutants on average, so one is essentially always there. A population of
10⁶ carries 0.2 to 0.35 on average, and at 2 × MIC only 9% of such populations
become resistant; the rest are cleared, by a concentration that fails every
time against 10⁸ cells. Lowering the mutation rate has the same effect as
lowering the population size (panel B), as it should if only their product
matters.

The number of mutants at the start is also very uneven between populations
(median 37, mean 67, largest of 20 000 simulated populations 36 758; see the
validation figure in [model.md](model.md)). This is the Luria-Delbrück
distribution, and it is why identical treatments of identical populations can
end differently.

The upper edge of the window does not move in any of these runs. Getting past
4 × MIC in one step would need a double mutant to be present, and even at
10¹⁰ cells that is rare (1 population in 200 at 8 × MIC).

## 7. Stopping the drug

`experiments/09_withdrawal.py`, 100 populations per curve.

![withdrawal](../figures/09_withdrawal.png)

*A: 5 days at 2 × MIC, then no drug for six months, for three costs of
resistance. B: 2 × MIC given continuously or with breaks. C: the same data as
B plotted against the time actually spent on drug.*

**Resistance goes much more slowly than it comes.** Five days of exposure take
the average MIC from 1 to 16. After the drug is withdrawn, with the default
10% cost, the average MIC is still 15 a month later and it takes about 45 days
to fall to around 5. After six months 19% of cells are still resistant. With
a 5% cost, 92% are still resistant after six months; with 20% it takes about
three months to get back to a sensitive population. The loss happens in steps,
because each step needs a less resistant genotype to be regenerated by rare
back mutation (or to have survived at very low numbers) and then to out-compete
the resident with a fitness advantage of only a few percent.

The model has no compensatory mutations, which in real bacteria often remove
the cost without removing the resistance (Andersson & Hughes 2010). Real
reversal would be slower still.

**Breaks do not undo anything.** Because losing resistance takes months, a
day or three without drug does not set the population back. In panel C the
four curves fall on top of each other: the population reaches MIC ×8 after
3 to 3.5 days of cumulative exposure, whether those days are consecutive or
spread over almost two weeks.

## 8. Does it depend on the drug?

`experiments/11_robustness.py`, 100 populations per cell. Same design as
section 3 on a coarser grid.

![robustness](../figures/11_robustness.png)

Two properties of the drug were varied. Making the kill curve saturate just
above the MIC (so that higher peaks kill no faster, as is said of
"time-dependent" antibiotics) changes almost nothing. The advantage of the
daily peak in this model does not come from killing the wild type faster; it
comes from reaching a concentration that the first mutant cannot grow in.

The half-life matters a great deal. With a half-life of 1 hour, once-daily
dosing fails at every dose because the drug is gone for most of the day; the
schedule that does best is now every 12 hours. With a half-life of 12 hours, dosing every
48 hours works and is the most economical. The rule from section 3 holds in
all four panels, but where the best interval lies scales with the half-life.

## 9. Summary

How do different exposure patterns influence the rate of resistance evolution?
In this model:

1. **Level.** Resistance evolves at any sustained concentration between
   roughly 1/5 and 4 times the MIC, fastest (about 12 hours) just under
   twice the MIC, and not at all above the MIC of the first mutant.
2. **Timing.** For the same amount of drug, dose timing can decide between
   resistance, relapse and clearance. Many small doses are worst. Fewer,
   larger doses are better until the gaps let the bacteria regrow.
3. **Interruptions.** Missed doses and short courses lead to failure with
   sensitive bacteria, unless the dose was marginal anyway.
4. **Rate of increase.** A dose that rises slowly selects high-level
   resistance in every population; the same final dose applied at once
   selects none. The threshold is sharp.
5. **Supply.** All of this presupposes that mutants exist. Small populations
   or low mutation rates make resistance a matter of luck.
6. **Reversal.** Resistance is acquired in days and lost over months, so
   breaks in exposure only postpone it.

The common thread: resistance evolves fastest when the drug suppresses the
sensitive strain while leaving room for the next mutant to grow, and when that
situation is kept up long enough or re-created at each step. It is prevented
by getting above the first mutant's MIC quickly and staying there until
nothing is left.

These are properties of a deliberately simple model. What it leaves out is
listed in [model.md](model.md#9-what-the-model-leaves-out).

## References

- Andersson DI, Hughes D (2010). Antibiotic resistance and its cost: is it possible to reverse resistance? *Nat Rev Microbiol* 8:260–271.
- Drlica K (2003). The mutant selection window and antimicrobial resistance. *J Antimicrob Chemother* 52:11–17.
- Gullberg E, Cao S, Berg OG, Ilbäck C, Sandegren L, Hughes D, Andersson DI (2011). Selection of resistant bacteria at very low antibiotic concentrations. *PLoS Pathog* 7:e1002158.
- Lindsey HA, Gallie J, Taylor S, Kerr B (2013). Evolutionary rescue from extinction is contingent on a lower rate of environmental change. *Nature* 494:463–467.
- Luria SE, Delbrück M (1943). Mutations of bacteria from virus sensitivity to virus resistance. *Genetics* 28:491–511.
- Toprak E, Veres A, Michel JB, Chait R, Hartl DL, Kishony R (2012). Evolutionary paths to antibiotic resistance under dynamically sustained drug selection. *Nat Genet* 44:101–105.
