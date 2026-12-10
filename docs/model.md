# The model

This page describes what is being simulated, why the pieces were chosen, and
how the simulation was checked. The code lives in `src/resevo/`.

Units: time in hours, drug concentration in multiples of the wild-type MIC.

![model structure](../figures/02_model.png)

## 1. Genotypes

Bacteria differ only in how many resistance mutations they carry,
$k = 0, 1, \dots, n$ (default $n = 3$). Genotype 0 is the sensitive wild type.
Each mutation

- multiplies the MIC by a factor $f$ (default 4), so $\mathrm{MIC}_k = f^k$, and
- lowers the birth rate by a fraction $c$ (default 10%), so $b_k = b_0 (1-c)^k$.

This is the simplest picture of stepwise chromosomal resistance, where several
mutations each add a few-fold to the MIC (target-site mutations for
fluoroquinolones are the textbook example), and of the common observation that
resistance mutations slow growth when the drug is absent (Andersson & Hughes
2010).

## 2. Growth, death and the effect of the drug

A growing cell of genotype $k$ divides at rate

```math
\lambda_k = b_k \left(1 - \frac{N}{K}\right)
```

where $N$ is the total population and $K$ the density at which growth stops.
It dies at rate $d + \delta_k(C)$, where $d$ is a background death rate and
$\delta_k$ the extra death caused by a drug concentration $C$.

For $\delta_k$ I use the pharmacodynamic function of Regoes et al. (2004),
which was fitted to time-kill curves of *E. coli* for five antibiotics. Written
as a net growth rate at low density, $\psi_k(C) = \psi_{\max,k} - \delta_k(C)$
with $\psi_{\max,k} = b_k - d$:

```math
\delta_k(C) = \frac{(\psi_{\max,k} - \psi_{\min})\,(C/\mathrm{MIC}_k)^{\kappa}}
                   {(C/\mathrm{MIC}_k)^{\kappa} - \psi_{\min}/\psi_{\max,k}}
```

Three things to read off from this:

- no drug, no extra death: $\psi_k(0) = \psi_{\max,k}$;
- at $C = \mathrm{MIC}_k$ growth and death cancel exactly, $\psi_k = 0$, which
  is what MIC means;
- at very high concentration the net rate levels off at $\psi_{\min} < 0$.
  The Hill coefficient $\kappa$ sets how sharply the curve bends in between.

![pharmacodynamics](../figures/01_pharmacodynamics.png)

Because crowding acts on births and not on deaths, a costly mutant really is
at a disadvantage in a full population. With the wild type at equilibrium
($\lambda_0 = d$), a rare mutant grows at $d\,(b_k/b_0 - 1) < 0$. Together with
mutation this gives the classic mutation-selection balance: single mutants sit
at a frequency of about $\mu / c$ in an untreated population.

The same argument with drug present gives the **minimal selective
concentration** (MSC), the lowest concentration at which a mutant gains on the
wild type. A mutant invades when

```math
\frac{b_k}{b_0}\,\bigl(d + \delta_0(C)\bigr) > d + \delta_k(C).
```

With the default parameters the MSC of the first mutant is about 0.05 × MIC
(`resevo.minimal_selective_concentration`). Gullberg et al. (2011) measured
MSCs between 1/4 and 1/230 of the MIC by competing strains directly, so this
is in a realistic range.

## 3. Mutation

At every division the daughter cell gains one resistance step with probability
$\mu$ and loses one with probability $\mu_{\text{back}}$. Mutations therefore
only happen when cells divide, and only one step at a time.

## 4. Dormant cells

A growing cell becomes dormant at rate $\sigma$; a dormant cell wakes up at
rate $\omega$. Dormant cells do not divide, do not mutate and are not killed by
the drug (Balaban et al. 2004). In an untreated population a fraction
$\sigma / (\sigma + \omega) \approx 10^{-3}$ of cells is dormant.

I added this after a first version without it cleared every infection within
a few hours of the first adequate dose, which made questions about course
length and missed doses meaningless. With a dormant fraction, the kill curve
becomes biphasic (fast at first, then limited by how quickly dormant cells
wake up) and clearing $10^8$ cells takes about five days. Set `to_dormant=0`
to get the simpler model back.

## 5. Drug exposure

The concentration $C(t)$ is an input, defined in `regimens.py`:

| class | pattern |
|---|---|
| `NoDrug` | nothing |
| `Constant(conc, start, stop)` | fixed level, e.g. an infusion or drug in the medium |
| `Dosing(dose, interval, half_life, n_doses, adherence)` | bolus doses that decay exponentially and add up; each dose is taken with probability `adherence` |
| `Ramp(final_conc, doubling_time)` | concentration doubles at a fixed pace up to a ceiling |
| `OnOff(conc, on, off)` | switched on and off periodically |
| `Custom(func)` | any function of time |

For `Dosing`, a dose $D$ given at time $t_i$ contributes
$D\,e^{-k_e (t - t_i)}$ with $k_e = \ln 2 / t_{1/2}$ (one-compartment
kinetics, instant absorption). The area under the curve of one dose is
$D / k_e$, so `Dosing.from_average` can pick the dose that delivers a given
total amount of drug for any dosing interval. The default half-life is 4 h.

## 6. Parameters

| symbol | name in code | default | comment |
|---|---|---|---|
| $n$ | `n_mutations` | 3 | resistance steps available |
| $f$ | `mic_fold` | 4 | fold increase in MIC per step |
| $c$ | `cost` | 0.10 | birth rate lost per step; measured costs range from none to well over 20% |
| $b_0$ | `birth` | 1.1 h⁻¹ | wild-type birth rate; net growth 1.0 h⁻¹ is a doubling time of about 40 min |
| $d$ | `death` | 0.1 h⁻¹ | background death; sets how much turnover (and so mutation) there is in a full population |
| $\psi_{\min}$ | `psi_min` | −5 h⁻¹ | net rate at saturating drug; same order as the maximal kill rates in Regoes et al. (2004) |
| $\kappa$ | `kappa` | 1.5 | Hill coefficient; Regoes et al. report values from roughly 0.5 to 2.5 depending on the drug |
| $\mu$ | `mu` | 10⁻⁷ | per division. Real values depend strongly on drug and species; this is on the high side. varied in [results, section 6](results.md#6-population-size-and-mutation-rate) |
| $\mu_{\text{back}}$ | `mu_back` | 10⁻⁹ | reversion needs one specific change, so it is rarer |
| $\sigma$ | `to_dormant` | 10⁻⁴ h⁻¹ | gives a dormant fraction of 10⁻³ |
| $\omega$ | `wake` | 0.1 h⁻¹ | order of magnitude from Balaban et al. (2004) |
| $K$ | `capacity` | 10⁸ | the standing population is $K(1 - d/b_0) \approx 9\times10^7$ |
| | `inoculum` | 1000 | wild-type cells at the start of the drug-free burn-in |

These are meant to be plausible for a fast-growing Gram-negative and a
bactericidal drug, not fitted to any particular pair. Where a result depends
heavily on a parameter, the results page says so.

## 7. Simulation algorithm

The model is a continuous-time Markov chain. Simulating every single birth and
death (Gillespie's direct method) is hopeless with $10^8$ cells, so the code
uses a fixed-step tau-leap (Gillespie 2001). In each step of length
$\Delta t$, for every genotype with $A_k$ growing and $D_k$ dormant cells:

1. births $\sim \mathrm{Poisson}(\lambda_k A_k \Delta t)$
2. deaths $\sim \mathrm{Binomial}\bigl(A_k,\ 1 - e^{-(d + \delta_k)\Delta t}\bigr)$
3. of the newborns, $\mathrm{Binomial}(\text{births}, \mu)$ move up one
   genotype, and of the rest $\mathrm{Binomial}(\cdot, \mu_{\text{back}})$ move
   down
4. $\mathrm{Binomial}(A_k, 1 - e^{-\sigma \Delta t})$ cells go dormant and
   $\mathrm{Binomial}(D_k, 1 - e^{-\omega \Delta t})$ wake up

Drawing deaths and switches from binomials means a count can never drop below
zero, and a population that hits zero stays there. The drug concentration is
taken at the midpoint of the step. All replicates are advanced together as one
numpy array, so 300 replicates cost barely more than one. The default step is
0.02 h.

Every replicate starts 24 h before treatment from 1000 wild-type cells and
grows up without drug. It therefore arrives at $t = 0$ at carrying capacity
with a random number of resistant mutants that arose along the way.

## 8. Checks

![validation](../figures/10_validation.png)

**A. Against the ODE.** `resevo/ode.py` integrates the deterministic version
of the same model. The mean of many stochastic runs should follow it as long
as no population goes extinct, and it does.

**B. Step size.** Median time to resistance and time to clearance do not move
when the step is changed between 0.01 and 0.1 h; at 0.2 h a small bias
appears. The step used for the experiments (0.02 or 0.05 h) is on the safe
side.

**C. Jackpots.** The number of mutants present at the start of treatment is
nothing like Poisson: most populations have a few dozen, a few have hundreds
or thousands because a mutation happened early during growth and had time to
multiply. This is the Luria & Delbrück (1943) distribution, and it comes out of
the simulation without being put in. It matters because it is exactly this
pre-existing variation that decides whether some treatments work.

The unit tests in `tests/` cover the same ground more formally: the
pharmacodynamic function crosses zero at the MIC, doses decay with the right
half-life and deliver the right AUC, the untreated population settles at
$K(1 - d/b_0)$, the dormant share settles at $\sigma/(\sigma+\omega)$, and
mutant frequency in an untreated population approaches $\mu/c$.

## 9. What the model leaves out

- **Horizontal gene transfer.** In many real pathogens resistance arrives on
  plasmids rather than by mutation. That changes the supply of resistance
  completely and is not modelled.
- **The immune system.** Here the drug has to kill the very last cell. In a
  patient with working immunity it only has to get numbers low enough.
- **Space.** One well-mixed compartment; no biofilm, no tissue with poor drug
  penetration.
- **Other bacteria.** Most resistance selection during real treatment happens
  in the gut flora, not in the infection being treated. This is the main
  argument for short courses and the model cannot see it.
- **A richer genotype space.** One linear path, identical steps, no epistasis,
  no compensatory mutations that remove the cost.
- **Pharmacology detail.** Instant absorption, a single compartment, no
  protein binding, no post-antibiotic effect, and killing that does not depend
  on growth rate (apart from dormancy).
- **Only one drug.** No combinations and no cycling between drugs.

The conclusions should be read as statements about the logic of selection
under different exposure patterns, not as dosing advice.

## References

- Andersson DI, Hughes D (2010). Antibiotic resistance and its cost: is it possible to reverse resistance? *Nat Rev Microbiol* 8:260–271.
- Balaban NQ, Merrin J, Chait R, Kowalik L, Leibler S (2004). Bacterial persistence as a phenotypic switch. *Science* 305:1622–1625.
- Gillespie DT (2001). Approximate accelerated stochastic simulation of chemically reacting systems. *J Chem Phys* 115:1716–1733.
- Gullberg E, Cao S, Berg OG, Ilbäck C, Sandegren L, Hughes D, Andersson DI (2011). Selection of resistant bacteria at very low antibiotic concentrations. *PLoS Pathog* 7:e1002158.
- Luria SE, Delbrück M (1943). Mutations of bacteria from virus sensitivity to virus resistance. *Genetics* 28:491–511.
- Regoes RR, Wiuff C, Zappala RM, Garner KN, Baquero F, Levin BR (2004). Pharmacodynamic functions: a multiparameter approach to the design of antibiotic treatment regimens. *Antimicrob Agents Chemother* 48:3670–3676.
