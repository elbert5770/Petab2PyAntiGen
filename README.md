# Petab2PyAntiGen

[PEtab](https://petab.readthedocs.io) states a parameter-estimation problem as an SBML file and
five or six TSV tables. For regular models that is huge: the SBML of the benchmark problem
Zheng_PNAS2012 is 95 kB for what is, in the paper, a few rules.
[PyAntiGen](https://github.com/elbert5770/PyAntiGen) writes the same problem as Python
f-strings that loop over species, isotopes and compartments, keeps compartment volumes explicit,
names species `<species>_<Compartment>`, and puts the estimation problem in
`Optimizer_settings.py` / `Loss_config.py` / `Update_opt_parameters.py` / `Update_parameters.py`.

This repository is a tool for doing that conversion, plus the converted problems.

```
petab2pyantigen/    the tool: PEtab reader, reference simulator, SBML->Antimony, emit, verify, stats
problems/<Name>/    one PyAntiGen project per converted problem (Model_run.py, Modules/, ...)
antimony_modules/   the reaction modules (f-string loops)
antimony_models/    parameters, initial conditions, manual rules, events  (+ generated reactions)
data/               measurements, wide format
tests/              each converted problem is tested against PEtab
.agents/skills/     how to convert a problem (worked example: Zheng_PNAS2012)
```

## Setup

Python >= 3.11. Everything is installed into `.venv/` (git-ignored).

```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python -m pip install --no-deps -e .
```

## The tool

```powershell
# SBML -> Antimony through Tellurium, minus `X is "..."` lines, annotations and notes
python -m petab2pyantigen antimony <PEtab dir>\model.xml

# parameters.csv, InitialConditions.csv and the wide data csv from a PEtab problem
python -m petab2pyantigen emit <PEtab dir> --model Zheng_PNAS2012

# does the PyAntiGen project reproduce PEtab? (nominal + random parameters)
python -m petab2pyantigen verify --petab <PEtab dir> --project problems/Zheng_PNAS2012 --experiment Zheng

# size of the PEtab problem vs the PyAntiGen project
python -m petab2pyantigen stats <PEtab dir> --model Zheng_PNAS2012 --modules Histone/methylation_Zheng_PNAS2012.py
```

The PEtab problems themselves are not copied here; point at a checkout of the PEtab benchmark
collection (tests look for `../petab-benchmark-problems`, or `PETAB_BENCHMARK_DIR`).

## Zheng_PNAS2012

Combinatorial methylation of histone H3 K27 and K36 (Zheng et al., PNAS 2012): 15 states on a
4 x 4 lattice, 44 rate constants, inflow/dilution, a pre-equilibration then a 25 h time course.

| | PEtab | PyAntiGen |
| --- | --- | --- |
| reactions, rules | 2,832-line SBML (95 kB), 60 reaction function definitions | `antimony_modules/Histone/methylation_Zheng_PNAS2012.py`, 3 loops |
| observables, noise | `observables.tsv`, 15 long formulas (5 kB) | one loop in `Loss_config.py` + assignment rules |
| conditions | `conditions.tsv` + pre-equilibration | one event, one untracked block |
| data | 61-row long table | 4 rows x 15 columns |

```powershell
cd problems\Zheng_PNAS2012
python Model_run.py --simulate Zheng              # figure in results/Zheng_PNAS2012/
python Model_run.py --optimize Zheng --no-fit     # objective at PEtab's nominal parameters
python Model_run.py --optimize Zheng              # fit all 45 parameters (log10, [1e-5, 1e3])
```

Setup note: the single shared sigma uses PyAntiGen's `"sigma_pool"` option, which is newer than
the 2.1.6 release; install the PyAntiGen checkout with `pip install --no-deps -e ../PyAntiGen`.

Checked against PEtab (`tests/test_zheng.py`): observables agree to ~1e-11 at the nominal and at
random parameters, and the objective at the nominal parameters is PEtab's: one pooled sigma =
0.0023395, -log L = -278.3335 (the engine prints -363.47, the same number without the
constant n/2 (1 + ln 2 pi)).

### How much does it compress?

`python benchmarks/Zheng_PNAS2012/compression.py` writes `benchmarks/Zheng_PNAS2012/COMPRESSION.md` and `compression.png`: the model (SBML, Tellurium's
Antimony, the Antimony PyAntiGen generates, the module that generates it) and, separately, the estimation problem (each PEtab
table against the PyAntiGen files that replace it), by bytes, code lines and gzip, with the module's growth from a 2 x 2 to a
12 x 12 lattice. In short: the module is 31x smaller than the SBML (8x after gzip) and does not grow with the system; the
generated Antimony is no shorter than Tellurium's; the estimation problem is about the same size in bytes as PEtab's tables
(48 code lines state it, against 156 table lines) and larger for conditions.

### AMICI (WSL)

AMICI does not run on native Windows. In WSL (the default `ubuntu-amici` distro has `/opt/venv` with AMICI 1.1.0
and the toolchain) run the same project with the venv first on `PATH`, so that AMICI's own SWIG (4.5.1) is used,
not the system one (4.2.0, which compiles a model that then fails to load), and the PyAntiGen checkout on `PYTHONPATH`:

```bash
export PATH=/opt/venv/bin:$PATH PYTHONPATH=/mnt/c/Users/elber/Documents/git/PyAntiGen
cd /mnt/c/Users/elber/Documents/git/Petab2PyAntiGen/problems/Zheng_PNAS2012
python Model_run.py --simulate Zheng --backend amici --compare   # AMICI vs RoadRunner: 1e-7 relative
python Model_run.py --optimize ZhengAMICI                        # L-BFGS-B with the analytic gradient
python Model_run.py --optimize ZhengLM                           # Levenberg-Marquardt (sigma declared: LM needs known sigmas)
```

The model compiles in about a minute (cached in `~/.cache/pyantigen/amici_models`). The AMICI trajectories
agree with RoadRunner to 1.1e-7 relative, including the 1e5 h pre-equilibration and the event.

### Comparing the routes

`benchmarks/Zheng_PNAS2012/` fits Zheng by every route from the same perturbed start (seed 1) and scores each fitted parameter vector
with one objective, PEtab's own (SBML + tables, RoadRunner, steady-state pre-equilibration), so the routes are compared on the
same footing whatever engine produced them:

```bash
benchmarks/Zheng_PNAS2012/run_all_fits.sh   # WSL/Linux: the fits (about 15 minutes in total), writes benchmarks/Zheng_PNAS2012/fits/*.json
python benchmarks/compare_fits.py --problem Zheng_PNAS2012   # any platform: writes COMPARISON.md and comparison.png there
python benchmarks/plot_fits.py --problem Zheng_PNAS2012      # writes fits.png there: every route's final fit over the data
```

* **`benchmarks/Zheng_PNAS2012/COMPARISON.md`** is the table (evaluations, wall-clock, NLL under the PEtab reference, how far the
  parameters moved from PEtab's published ones); **`comparison.png`** plots time to fit by route.
* **`fits/<route>.json`** (next to it) holds each route's fitted parameters, so a route can be re-scored or compared pairwise.
* The routes: PyAntiGen on RoadRunner (Nelder-Mead), PyAntiGen on AMICI (L-BFGS-B with the gradient; Levenberg-Marquardt with
  sigma declared), and PEtab straight through AMICI with no PyAntiGen (`benchmarks/amici_direct.py`). The LM fit is run three ways,
  because the derivative route depends on the observables: **bare result columns** (Zheng's own: exact chain rule, 48 s),
  **callables of the table** (not bare, as a difference of simulations is: only the observable is differenced, 67 s) and
  **finite differences of the whole loss** (what non-bare observables took before, 294-303 s). All three converge to the same
  NLL. Zheng has 45 parameters; a model with 9-18 has proportionally fewer loss passes in the old route, so its saving is smaller.
* Single-model checks: `Model_run.py --simulate Zheng --backend amici --compare` prints AMICI against RoadRunner column by
  column (1.1e-7 relative); `python -m petab2pyantigen verify ...` compares PyAntiGen with the PEtab reference.

PyAntiGen's AMICI gradient used to be assembled from ~580 finite-difference re-evaluations of its Python loss (1.9 s) and a
15-panel progress figure was redrawn at every improvement; AMICI itself was under 2% of the time. PyAntiGen now takes the
chain-rule gradient (and Levenberg-Marquardt Jacobian): exact for observables that are bare result columns, and with only the
observable (or, for a composite, its aggregation) differenced otherwise; it draws the progress figure once, when the fit ends (`PYANTIGEN_PROGRESS_FIGURE=live` brings back the refreshing one).

Rate constants are named as in PEtab (`k00_01` = K27me0K36me0 -> K27me0K36me1); the 15 observables
are `observable_K27me<a>K36me<b>`.

## Zhao_QuantBiol2020

COVID-19 in Wuhan, Hubei and the rest of China (Zhao et al., Quantitative Biology 2020): a three-reaction chain
`Susceptible -> Unquarantined -> Quarantined -> Confirmed`, fitted to the cumulative confirmed cases of seven datasets
(three regions x up to three stages of control). It is the opposite of Zheng: the model is tiny and the weight is in the
**conditions**. PEtab selects each dataset's rates, population and initial infections with six 0/1 trigger parameters
multiplied into SBML rules (`R := Trigger_Wuhan * (Trigger_Stage_I * R_Stage_I_Wuhan + ...)`, and the same for gamma_1,
gamma_2, the population and four initial assignments). Here:

* `antimony_modules/Epidemic/siqc_Zhao_QuantBiol2020.py`: the three reactions (one `custom_conc_per_time` law, two `MA`) and
  the rules `alpha := R * gamma_1`, `beta := ...`.
* `data/Zhao_QuantBiol2020_conditions.csv`: one row per (region, stage): population, initial infections and PEtab's nominal
  `R, gamma_1, gamma_2`. **The tool derives it:** `emit.effective_condition_values` sets each condition's overrides in the
  SBML, resets, and reports which model quantities differ between conditions (`emit.varying`); `write_condition_table_csv`
  writes the independent ones.
* `Experiment.py` loops over that table, one replicate per condition; `Update_parameters.py` gives a replicate its values
  (and sets the initial species directly: RoadRunner evaluates initial assignments only on load);
  `Update_opt_parameters.py` maps a fitted `R_Stage_I_Wuhan` onto the model's `R` in that replicate only.
* PEtab estimates one `sd` per dataset (7); PyAntiGen's default, one profiled sigma per replicate, is the same model.

```powershell
cd problems\Zhao_QuantBiol2020
python Model_run.py --simulate Zhao              # figure in results/Zhao_QuantBiol2020/
python Model_run.py --optimize Zhao --no-fit     # the objective at PEtab's nominal parameters
python Model_run.py --optimize ZhaoAMICI         # WSL: L-BFGS-B with the AMICI gradient
```

Checked against PEtab (`tests/test_zhao.py`): the observables agree to ~4e-9 relative at the nominal and at random parameters;
the benchmark's own `simulations.tsv` is a real simulation here (unlike Zheng's) and the reference reproduces it to 1e-7;
the engine's objective at the nominal parameters is the sum over the seven datasets of `(n/2) ln(SSE/n)` computed from PEtab's
simulation (520.627), with "21 parameters + 7 estimated sigmas = 28", PEtab's own count.

`benchmarks/Zhao_QuantBiol2020/COMPARISON.md` and `COMPRESSION.md` hold the route comparison and the size comparison. The
landscape has several optima, so the three single-start fits end at different points (PEtab's published parameters score NLL
520.6; PyAntiGen on AMICI reaches 387.5, PEtab straight through AMICI 390.7, Nelder-Mead on RoadRunner 426.5): wall-clock
alone does not say which route is better.

## Weber_BMC2015

PKD, PI4KIIIbeta and CERT signalling at the Golgi (Weber et al., BMC Systems Biology 2015): 7 species, 20 reactions with
feedback between three cycling proteins, fitted to 135 measurements of 8 observables in two conditions. What it adds to the
two earlier problems:

* **Time-driven inputs written as condition parameters.** PEtab gives each condition a flag, a dose and a time per stimulus,
  and SBML rules (`u5 := piecewise(0, time - PdBu_time < 0, PdBu_dose)`) turn them into four inputs. Here the inputs are
  parameters that events set (`Modules/Events.py`: `CONDITIONS`), after a pre-equilibration with every input off.
* **Observables with fitted scale factors.** `yPKDpN0 := PKDDAGa_Cyt * scale_yPKDpN0` is a rule of the module; the scale is an
  ordinary fitted parameter.
* **Mixed noise.** Five noise parameters are estimated (profiled per observable; `yPKDpN0` is measured in both conditions, so
  the two loss elements share a `sigma_block`) and three, those of the "total" observables, are fixed by PEtab
  (`estimate = 0`) and declared in `Loss_config.KNOWN_SIGMA`. The engine reports PEtab's own parameter count: 31 + 5 = 36.
* **Replicate measurements** at one time are several rows of the data file (`emit.write_condition_data_csv`).

```powershell
cd problems\Weber_BMC2015
python Model_run.py --simulate Weber              # figure in results/Weber_BMC2015/
python Model_run.py --optimize Weber --no-fit     # the objective at PEtab's nominal parameters: NLL 112.145
python Model_run.py --optimize WeberAMICI         # WSL: L-BFGS-B with the AMICI gradient
```

Checked against PEtab (`tests/test_weber.py`): the reference simulator reproduces the benchmark's `simulations.tsv` (5e-8
relative); PyAntiGen's observables agree with it to ~1e-8 relative at the nominal parameters and at 7 of 8 random sets (the
reference solver itself fails on the eighth); the engine's objective at the nominal parameters, 112.145, equals the sum over
noise groups scored the way PEtab treats each (estimated: profiled; fixed: declared).

`benchmarks/Weber_BMC2015/` holds the comparison, `fits.png` (every route's final fit over the data) and the size comparison.
From the start every route shares (seed 1) PyAntiGen's AMICI L-BFGS-B does **not** converge usefully: the first line search steps 30
in log10 space and the fit ends in a corner of the box (engine NLL 12,485, against 112.15 at PEtab's parameters). The
gradient is not at fault (it matches finite differences of the reference to 7e-8); from seeds 2, 3 and 4 the same route
converges to NLL 112.18-112.28 in 300-430 evaluations (72-97 s), against 1,148 evaluations (235 s) for PEtab straight through AMICI
from seed 2. One start per route is not enough on this problem.

## Sneyd_PNAS2002

The type-2 IP3 receptor (Sneyd and Dufour, PNAS 2002), fitted to nine time courses of calcium release at different constant IP3 and
Ca2+: six receptor states, ten first-order transitions, 135 measurements of one observable, the open probability. The smallest and
fastest of the problems, and the plainest: no events, no pre-equilibration, no inputs.

* `antimony_modules/Calcium/ip3r_Sneyd_PNAS2002.py`: the ten transitions as a list of (from, to, coefficient) that one loop turns
  into reactions, the rules `L1, L3, L5` that close the thermodynamic cycles, and the observable as a rule,
  `open_probability := (0.9 * IPR_A + 0.1 * IPR_O)^4`.
* `data/Sneyd_PNAS2002_conditions.csv`: the nine rows of constant IP3 and Ca2+; the tool derives it (`emit.effective_condition_values`
  finds that only those two quantities vary). `Update_parameters.py` sets them on each replicate.
* PEtab's one noise parameter, `sigma`, is shared by all 135 points: the nine loss elements carry the same `sigma_block`, so there is
  one profiled sigma. PyAntiGen reports PEtab's own parameter count, 14 + 1 = 15.

```powershell
cd problems\Sneyd_PNAS2002
python Model_run.py --simulate Sneyd              # figure in results/Sneyd_PNAS2002/
python Model_run.py --optimize Sneyd --no-fit     # the objective at PEtab's nominal parameters: NLL -511.349
python Model_run.py --optimize SneydAMICI         # WSL: L-BFGS-B with the AMICI gradient
python Model_run.py --optimize SneydLM            # WSL: Levenberg-Marquardt, sigma declared
```

Checked against PEtab (`tests/test_sneyd.py`): observables agree to ~3e-8 relative at the nominal and at random parameters; the
engine's objective at the nominal parameters, -511.349, equals the reference score (the benchmark's sigma is the ML one to 0.1%).
**The benchmark's `simulations.tsv` has conditions 5 and 6 (3 and 10 uM Ca2+) swapped**: seven conditions agree with the reference to
1e-6 and those two carry each other's curves. AMICI's own PEtab importer gives the same log-likelihood (319.7918) and the same curves
as the reference, so the conversion is held to the SBML and `conditions.tsv`; the test documents the swap.

`benchmarks/Sneyd_PNAS2002/` holds the comparison, `fits.png` and the size comparison. Every route, from two perturbed starts, ends within
0.025 NLL of PEtab's optimum: PyAntiGen's LM (19-38 evaluations, 9-14 s) is the fastest and reaches an NLL 0.0004 below PEtab's published
fit, so that is not quite converged; L-BFGS-B on AMICI, PyAntiGen's and PEtab straight through, takes 19-26 s; Nelder-Mead on RoadRunner
needs 4,455 evaluations (41 s). A cold PyAntiGen AMICI run includes compiling the model (about three minutes here), which a warm run
does not.

## Smith_BMCSystBiol2013

Insulin signalling, oxidative stress and FOXO1 in an adipocyte (Smith et al., BMC Systems Biology 2013): 133 species, 367 reactions,
36 conditions (insulin dose-response, an insulin time course, H2O2 with and without insulin, FOXO1 and MnSOD after H2O2), 62
measurements of nine observables, every sigma declared as 1. The largest of the problems, and the first whose model is the compression.

* `antimony_modules/Signaling/insulin_ros_foxo_Smith_BMCSystBiol2013.py`: four classes. The FOXO1 network is 16 modification states
  (Pa, Pd, Pe, pUb) in cytoplasm, nucleus and DNA-bound, 48 species from one loop; PEtab's ~150 FOXO1 rate constants are twelve
  numbers, a base rate and a factor per modification (`ktr_cn`, `f_Pe_cn`, ...). 313 reactions after merging the two Pa kinases and
  the transcription from 16 states. A species no reaction changes (`PP2A`, `SGK`, `E2F1`, the boundary species `Ins`,
  `extracellular_ROS`) is a parameter; the conditions are the five columns of `data/Smith_BMCSystBiol2013_conditions.csv`.
* The SBML's three insulin-pulse events are not simulated: every condition's last measurement is at or before its `t_ins`, and the second
  pulse is at 2880 min (`test_no_event_can_change_a_measured_value`).
* PyAntiGen reads a species in a rate law as a concentration; Smith's laws are amounts, so `amounts()` writes `V_Compartment * X`.

```powershell
cd problems\Smith_BMCSystBiol2013
python Model_run.py --simulate Smith                 # figure in results/Smith_BMCSystBiol2013/
python Model_run.py --optimize Smith --no-fit        # the objective at PEtab's parameters: NLL 888141 (half the sum of squares)
python Model_run.py --optimize SmithLM               # WSL: Levenberg-Marquardt, every sigma declared
```

Checked against PEtab (`tests/test_smith.py`): observables to ~5e-9 relative at the nominal and at random parameters; the engine's
objective equals the reference; **all 92 time derivatives equal the SBML's at random states (1e-11)**, which tests every reaction
including the rebuilt FOXO1 rates. This `simulations.tsv` is a real simulation (the reference matches it to 9e-8).

`benchmarks/Smith_BMCSystBiol2013/` holds the comparison, `fits.png` and the size comparison. The PEtab nominal point is not a fit
(NLL 888,141); the routes reach 23,500 to 29,000. From start 1 PyAntiGen's LM and PEtab straight through AMICI end at the same
optimum (24,535.4 and 24,535.6), LM in 107 evaluations and 11 minutes against 1,002 and 95 minutes. From start 2 PEtab straight
through AMICI converges to 24,985, PyAntiGen's LM reaches 23,542 (AMICI confirms it; the RoadRunner reference cannot integrate that
point) and then fails to take a step, so the engine reports it as not converged. PyAntiGen's L-BFGS-B stops at once from start 1
(zero iterations, although its gradient equals AMICI's exact one) and ends at 28,868 from start 2; Nelder-Mead on RoadRunner is at
27,782 after 3,000 evaluations (58 min). The AMICI routes need a looser solver tolerance with a retry ladder: the `piecewise` that switches
Akt and PKC on is an AMICI event, and where PIP3 crosses its threshold CVODE sometimes returns "a root after reinitialization"
(status -99), knife-edge in the parameters.

**The smoothed Akt/PKC switch.** `SMITH_PIP3_SWITCH_EPS=0.1` (an environment variable read by `Model_generate.py`; unset gives PEtab's
model) writes the switch as `(x + sqrt(x^2 + eps^2)) / 2` instead of `piecewise(x, x > 0, 0)`: no AMICI event, observables within
1e-4 relative and the objective within 0.4 of PEtab's (of ~2.4e4), but not PEtab's model, so the fits are scored on the exact
model. It removes the integration failures (no analytic-gradient failure in four fits, against 15 in one) and
changes the PyAntiGen results: L-BFGS-B no longer stalls (24,536.9 from start 1, 24,954.2 from start 2) and LM converges from both
starts, to 24,533.1 and to **20,865.2, the lowest objective of any route** (the exact model's LM, from the same start, failed at
23,542). Wall times in the comparison are inflated: the four smoothed fits ran at once. Generate it with
`$env:SMITH_PIP3_SWITCH_EPS = "0.1"; python Model_generate.py`, and regenerate without it (the repository keeps the exact files).

## Schwen_PONE2014

Insulin binding, internalisation and degradation in isolated hepatocytes (Schwen et al., PLoS One 2014): two receptor subpopulations (low and
high binding), 14 reactions, 19 conditions (insulin doses), 286 measurements of four observables, all **on a log10 scale** (`observableTransformation`),
**two estimated noise parameters**, six **log-normal priors**, and four ELISA series that each have their own offset, scale and saturation constant.
The smallest model so far, and the one that needed the most from the tooling.

* `antimony_modules/Signaling/insulin_receptor_Schwen_PONE2014.py`: one loop over the receptor type (binding, dissociation, internalisation,
  recycling, degradation; the high-binding receptors have `ka1 * ka2fold`, `kd1 * kd2fold`, `kin2`, `kout2`), unspecific binding, and the
  observables as log10 rules, one `observable_Insulin_nExpID<k>` per ELISA series. 12 reactions (the two `Uptake` totals nobody observes are dropped).
* The data file holds the log10 of the measurements (`tests/test_schwen.py` checks that `10 **` it is PEtab's table).
* The receptor numbers are initial amounts of fitted parameters (`Rec1 = ini_R1`, `Rec2 = ini_R1 * ini_R2fold`, in `_InitialConditions.csv`); a hook sets
  them for RoadRunner, AMICI differentiates the initial assignment. **This found a PyAntiGen bug**: AMICI 1.1.0's `get_initial_state_sensitivities()` puts
  every parameter's entries in the first parameter's slot, so the gradient with respect to `ini_R1` and `ini_R2fold` was zero and the first parameter's
  was wrong. `Scaled_amici.py` now reads them from a run that stops at t0 (regression test `tests/engine/test_amici_initial_sensitivity.py` in PyAntiGen).
* Two blocks of profiled sigma, each shared across observables and conditions (`sigma_pool` + `sigma_block`): `2 block(s), 286 points, k=28 + 2 = 30`, PEtab's count.
* PEtab's priors go to the engine's `analytic_gradient["priors"]` (AMICI routes only; RoadRunner's Nelder-Mead optimizes the data term). All fits are scored with PEtab's objective, priors included.

```powershell
cd problems\Schwen_PONE2014
python Model_run.py --simulate Schwen                # figure in results/Schwen_PONE2014/
python Model_run.py --optimize Schwen --no-fit       # RoadRunner objective at PEtab's parameters: NLL -454.867 (the priors add 0.414)
python Model_run.py --optimize SchwenAMICI           # WSL: L-BFGS-B with the exact gradient and the priors
```

Checked against PEtab (`tests/test_schwen.py`): each log10 observable to ~1e-9 at the nominal and at random parameters (the random sets move `ini_R1`
and `ini_R2fold`); all nine time derivatives equal the SBML's at random states; the engine's objective equals the reference; and, in WSL, the AMICI gradient of all 28
parameters (priors included) equals finite differences of the reference to ~1e-8. This `simulations.tsv` is a real simulation (9.7e-8).

All routes reach PEtab's optimum. PEtab's published parameters score NLL -454.453 (they are a fit: the priors included, nothing is lower). From three starts PEtab straight
through AMICI ends at -454.452 (+0.0006 to +0.0014) in 190 to 303 evaluations and 68 to 108 s; PyAntiGen's AMICI L-BFGS-B at -454.4519 to -454.4523 (+0.0006 to +0.0010: the same optimum) in 256 to 326 evaluations and 148 to 187 s (0.58 s per evaluation against 0.36 s, with the other fits of that benchmark running beside them; the first run of these fits stopped 0.001 to 0.006 short, see below; the paths differ from start to start, so the evaluation counts do). A gradient call is 0.43 s: AMICI 0.41 s (about 0.24 integrating, the rest turning its result vectors into numpy), the loss and chain rule 5 ms, and 18 ms to check that the fitted values are the model parameters. That check replaced re-deriving the map by central differences on RoadRunner (0.25 s: 57 replays of each of the 19 models per call): `ParameterReplay.jacobian` now replays once at a point moved by 10 % and, when every fitted name is a model parameter and no hook moves another one, uses the selection matrix; a hook that does, or a name only a hook understands, falls back to the differences (tests in PyAntiGen `tests/engine/test_parameter_replay.py`). Reading the data file once per call in the project's `Loss_config` had cost another 0.3 s until it was cached. Nelder-Mead on RoadRunner spends its 20,000
evaluations (48 min) and stops 0.26 and 0.46 NLL short, with parameters up to 3.5 decades away: without a gradient and without the priors, 28 parameters are slow. No integration failures,
no retries needed, no stalled line search: a smooth model. Both AMICI routes and PEtab's published point agree to 0.001 in the objective.
The fits ran against PyAntiGen at a87128b plus the uncommitted engine changes. **The three PyAntiGen AMICI fits were re-run after an engine fix**: with priors, L-BFGS-B was given a function value without them and a gradient with them (`Multistart.AnalyticObjective`; found on Raimundez_PCB2020, where it mattered a great deal), which stopped these fits 0.001 to 0.006 early; the numbers above are the re-run.

`benchmarks/Schwen_PONE2014/` holds the comparison, `fits.png` and the size comparison. No Levenberg-Marquardt route: PEtab estimates two noise parameters and least squares needs every sigma declared.
Compression: the definition is 2.2x smaller than SBML + conditions in bytes but 3.1x larger than the clean Tellurium Antimony (a 12-reaction model is too small for a loop to pay);
the measurement table (36 kB of repeated ids) becomes an 11 kB data file.

## SalazarCavazos_MBoC2020

EGFR dimerization, multisite phosphorylation and binding of GRB2 and SHC1 (Salazar-Cavazos et al., Mol Biol Cell 2020), generated from a rule-based
model: **618 reactions among 75 species named `species_1` ... `species_75`**, 4 conditions (an EGF dose and a 25 nM time course), 18 measurements of three
observables (percent of the receptor phosphorylated at Y1068, at Y1173, or anywhere), a declared sigma on every measurement, 6 estimated parameters.

* `antimony_modules/Signaling/egfr_grb2_shc1_SalazarCavazos_MBoC2020.py`: the anonymous species are 18 modification states of one receptor (Y1068
  unphosphorylated / phosphorylated / GRB2-bound; Y1173 unphosphorylated / phosphorylated / SHC1-bound; the other tyrosines unphosphorylated /
  phosphorylated) in four forms (free, ligand-bound, dimer donor, dimer receiver), plus EGF, GRB2 and SHC1: 72 + 3 = 75. The 618 reactions are **eight
  loops** over them (the counts add up exactly: 18 + 18 ligand, 324 dimerization over ordered pairs, 36 dissociation, 42 phosphorylation, 84 dephosphorylation, 96 adaptor).
  I found the structure from the reaction counts and rate-law parameters, not from names (the SBML has none).
* `tests/test_salazar.py` does not take that on trust: it matches PEtab's reaction graph against the generated one by colour refinement from four anchor species
  (EGF, free EGFR, GRB2, SHC1), which maps **all 75 species one to one, with every one of PEtab's 618 reactions having exactly one image with the same
  rate-law parameters**, and then compares all 75 time derivatives at random states and parameters (1e-9).
* The noise is a number in each row of `measurements.tsv` (`noiseParameters` = 0.67, 0.69, ...): a sigma column next to each measurement in the data file and
  `noise_column` in the loss config. Nothing is profiled, so Levenberg-Marquardt is a route here. `compare_fits` scores a numeric noise value as a declared sigma of that point.
* `EGFconc` (M) is the condition: the EGF species is set in `Update_parameters` (`EGFconc * NA * Vextra` molecules). The free GRB2 and SHC1 are initial amounts of the fitted totals
  (expressions in `_InitialConditions.csv` for AMICI, a hook for RoadRunner), as for Schwen's receptors.
* Found on the way: the reference simulator read rule variables (`pY1068`, `EGFRtot`: sums of species) once after the run instead of at each time, so a
  time course came out constant. It now selects them at every output time.

```powershell
cd problems\SalazarCavazos_MBoC2020
python Model_run.py --simulate Salazar               # figure in results/SalazarCavazos_MBoC2020/
python Model_run.py --optimize Salazar --no-fit      # the objective at PEtab's parameters: NLL 350.647 (-log L 367.188)
python Model_run.py --optimize SalazarLM             # WSL: Levenberg-Marquardt, every sigma declared
```

Checked against PEtab: observables to ~4e-10 relative at the nominal and at random parameters (a random set moves the GRB2 and SHC1 totals); the engine's objective equals the reference's;
this `simulations.tsv` is a real simulation (1.3e-8).

**PEtab's published parameters are not the optimum.** Every AMICI route from five perturbed starts ends at NLL 350.3207, **0.326 below the published 350.647**, with `SHC1_total` on its upper bound (1e6)
and `GRB2_total` at 3.7e5: PyAntiGen's LM in 27 to 32 evaluations and 17 to 18 s, its L-BFGS-B in 51 to 83 evaluations and 26 to 35 s (0.5 s per evaluation), PEtab straight through AMICI in 37 to 119 evaluations and 8 to 26 s
(0.22 s per evaluation; two of its five runs ended with L-BFGS-B's "ABNORMAL" line-search message at that same optimum). Nelder-Mead on RoadRunner stops 0.007 to 0.085 short after 221 to 841 evaluations. The model reproduces the data poorly
(the phosphorylation is faster than the 60 s of the first measurement, so the time courses are flat while the data rise; the dose response flattens where the data do not), which is PEtab's problem and not a conversion error.
`benchmarks/SalazarCavazos_MBoC2020/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 43x smaller in bytes than SBML + conditions (11 kB against 493 kB; 4.8x after gzip) and 6.2x smaller than the clean Tellurium Antimony (195 against 910 code lines)**,
the largest saving of the problems so far; the estimation problem is tiny (6 parameters, 18 measurements) and 3.9x larger on PyAntiGen's side.

## Raimundez_PCB2020

EGFR and MET signalling to ERK and AKT in two gastric cancer cell lines (Raimundez et al., PLoS Comput Biol 2020): **170 pre-equilibrated conditions** (cell line, medium, EGF and cetuximab), **79 scaled observables** (one per blot),
627 measurements with a declared sigma on each, **134 estimated parameters** with PEtab's 17 normal and 15 Laplace priors.

* `antimony_modules/Signaling/egfr_met_erk_akt_Raimundez_PCB2020.py`: 57 reactions (PEtab has 67: ten need the MET inhibitor, which is 0 in every condition, so they and their four species are not in the model; `KD_METinh` and
  `kdim_MMETinh`, which PEtab estimates for them, change nothing and are not fitted). Three phosphorylated dimer families share one chain, six activators of RAS and PI3K share another; every cell-line and medium effect is a rule of
  condition flags (`k := k__MKN1 * exp(HS746T * d_k__MKN1_2_HS746T)`); the 79 observables are one loop. Each condition is a pre-equilibration (an untracked block of 1e5 min with every input off) followed by an event that switches EGF and cetuximab on.
* The reference simulator needed four fixes (steady states computed once per pre-equilibration condition and by integration where Newton fails, amounts below 1e-20 of the largest zeroed, every condition restarted fresh): 52 s became 2 s, and it
  matches the benchmark's `simulations.tsv` to 3e-5 (that file's own steady state is about 1e-5 off).
* Three PyAntiGen engine features came out of it: **`share_models`** (170 replicates compile to 16 AMICI models, not 170), **`prune_sensitivities`** (AMICI differentiates a replicate only with respect to the parameters that can reach its observables:
  37 s to 16 s per gradient, the same gradient to 3e-8, and equal to finite differences of PEtab's reference to 1e-7 .. 1e-5), and **normal and Laplace priors on linear parameters**.
* Not run: Nelder-Mead on RoadRunner (134 parameters at about 10 s per evaluation: hours, and the priors are not in its objective) and Levenberg-Marquardt (a Laplace prior is not a sum of squares).

```powershell
cd problems\Raimundez_PCB2020
python Model_run.py --optimize Raimundez --no-fit    # the objective at PEtab's parameters: data term -26.138 (PEtab's NLL -3.5145 less the priors' 22.623)
python Model_run.py --optimize RaimundezAMICI        # WSL: L-BFGS-B with the exact gradient and the priors (about 16 s per evaluation)
```

Checked against PEtab: all 627 observables to 2e-9 absolute at the nominal parameters, identical log-likelihoods, 18 derivatives against the SBML's at random states and parameters, the engine's objective at a perturbed start equal to the reference's (26004.589).

**Results (two perturbed starts, 1,200-evaluation budget, two routes at once).** PyAntiGen's AMICI L-BFGS-B ends at NLL **-9.584 and -9.622** (PEtab's published parameters score -3.515) and used its whole budget; PEtab straight through AMICI stops with a line-search failure at -9.370 and -9.163 after 752 and 548 evaluations.
A gradient evaluation is 16 to 17 s on both routes (each fit took 4 to 6 hours, with the other fits running beside it). The PyAntiGen fits are not converged at the budget; their parameters differ from PEtab's published ones by a median of 0.016 and 0.006 decades and by at most 0.67.
**The first PyAntiGen fits, run before an engine fix, were wrong** (-4.86 and -1.98): with priors, L-BFGS-B was given an objective without them and a gradient with them, so it stopped early (`Multistart.AnalyticObjective`; the same fix moved the three Schwen fits to the direct route's optimum).
Re-scoring every fit with PEtab's objective (`compare_fits`) is what showed it: the recorded `objective` of a fit is the data term alone (the engine recalibrates it after the fit), and the optimizer's own value, -9.58405, equals the reference's total exactly.
`benchmarks/Raimundez_PCB2020/` holds the comparison, `fits.png` (a model-against-data scatter per signal: 79 observables in 170 conditions are too many for time courses) and the size comparison. **Compression: the definition is 3.3x smaller in bytes than SBML + conditions (24.6 kB against 82.0 kB), the same after gzip,
and 1.9x larger than Tellurium's clean Antimony; the estimation problem is 0.43x of PEtab's tables, mostly the measurements (a long data file, 45.5 kB against 85.3 kB).**

## Raia_CancerResearch2011

IL-13 signalling through JAK2 and STAT5 to SOCS3 and PD-L1 (CD274) in glioblastoma cells (Raia et al., Cancer Res 2011): **16 reactions, 14 species in two compartments (volumes 100 and 10)**,
4 IL-13 doses, 205 measurements of 8 observables (five with a fitted scale), 39 estimated parameters, of which **16 are the noise: sigma = `sd_abs + sd_rel * y` for each observable, both estimated.**

* `antimony_modules/Signaling/il13_jak2_stat5_Raia_CancerResearch2011.py`: the SBML's rate laws as written (`V_Cyt * k * Rec_Cyt`, `custom`; the engine reads a species in a rate law as its concentration), the observables as
  rules in concentrations (`X_Cyt / V_Cyt`: in a rule a substance-only species is an amount, which volumes of 1 had hidden until now), and for each observable the rule of its sigma, `sigma_observable_X := sd_X_abs + sd_X_rel * observable_X`.
  The constants 2.265 and 91 are parameters; the dose `il13_level` is set per condition; the recycling pool starts at the fitted `init_Rec_i` (an initial assignment). Reactions are named `v_...` (a reaction may not be named like a parameter).
* **A new engine feature, `noise_variable`**: a loss_config key naming the simulation column that is each point's sigma. The two noise parameters are then ordinary fitted model parameters, the loss is the full per-point Gaussian
  `0.5 sum w (r / sigma_i)^2 + sum w ln sigma_i` of the current evaluation, and AMICI's gradient carries the extra chain through the sigma column. It is not a sum of squares, so there is no Levenberg-Marquardt route.
  PyAntiGen: `tests/engine/test_model_sigma.py`; here the gradient equals finite differences of PEtab's independent objective to 4e-8 at a perturbed start (39 parameters, the noise ones included).
* The reference needs the signal inside the noise formula: `reference.noise_formula_of` evaluates `noiseParameter2 * (IL13_Rec + Rec + p_IL13_Rec)` with the simulated value, and `compare_fits.score` takes PEtab's full log-likelihood
  for such a problem (no noise parameter is profiled).

```powershell
cd problems\Raia_CancerResearch2011
python Model_run.py --simulate Raia               # figure in results/Raia_CancerResearch2011/
python Model_run.py --optimize Raia --no-fit      # the objective at PEtab's parameters: NLL 157.707 (-log L 346.090)
python Model_run.py --optimize RaiaAMICI          # WSL: L-BFGS-B on AMICI's gradient, the noise included
```

Checked against PEtab: observables to 3e-7 absolute (4e-9 relative) at the nominal and at random parameters, the engine's objective equal to the reference's (157.707), all 205 rows of the benchmark's own `simulations.tsv` to 1e-5.

**Results (three perturbed starts for the AMICI routes, two for Nelder-Mead).** PEtab's published parameters are not the optimum: every AMICI route ends at NLL **156.927 to 156.933, 0.78 below the published 157.707**, PyAntiGen's L-BFGS-B in 259, 459 and 337 evaluations
(0.6 to 1.0 s per evaluation) and PEtab straight through AMICI in 256, 238 and 266 (0.29 s per evaluation; the PyAntiGen route is again about twice as slow per evaluation, and these ran eight at a time). Nelder-Mead on RoadRunner (0.01 s per evaluation) is
still 9.7 and 11.7 above the published NLL after 20,000 evaluations. `benchmarks/Raia_CancerResearch2011/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 1.7x smaller in bytes than SBML + conditions (10.6 kB against 18.0 kB) but 0.8x after gzip and 3.4x
as large as Tellurium's clean Antimony: a 16-reaction model has nothing to loop over; the estimation problem is 0.49x of PEtab's tables, almost all of it the measurements (4.7 kB against 24.7 kB).**

## Rahman_MBS2016

An infection that worsens through three stages (normal, moderate, weak), is treated, and changes behaviour as it spreads (Rahman et al., Math Biosci 2016): **16 reactions among 7 species in one compartment of size 1**,
one condition that changes nothing, 23 yearly prevalences of one observable, a **declared sigma of 1 on every measurement** (the number 1 in `noiseParameters`), 9 estimated parameters (all log10).

* `antimony_modules/Epidemic/infection_stages_Rahman_MBS2016.py`: four loops (worsening, improvement, treatment, death of each of the seven states) plus recruitment and infection; the force of infection is a rule of the
  stage lists (`exp(-behavioural_change_rate * (I + T))` damps it as cases accumulate), the transmission rates of the normal and the weak stage are rules of fitted multiples of the moderate one. The constants 0.04 and 100 are
  parameters (`treated_transmission_relative`, `percent`); PEtab's `prevalence` rule is the observable `observable_prevalence`.
* The noise is a declared sigma: `sigma_method: fixed, sigma_value: 1` in the loss config, so **Levenberg-Marquardt is a route** here.
* No conditions table: PEtab's one condition has no parameter and no event.

```powershell
cd problems\Rahman_MBS2016
python Model_run.py --simulate Rahman               # figure in results/Rahman_MBS2016/
python Model_run.py --optimize Rahman --no-fit      # the objective at PEtab's parameters: NLL 0.0179 (-log L 21.153)
python Model_run.py --optimize RahmanLM             # WSL: Levenberg-Marquardt on AMICI's exact Jacobian
```

Checked against PEtab: the prevalence to 7e-8 absolute at the nominal and at random parameters, the engine's objective equal to the reference's, the 23 rows of the benchmark's `simulations.tsv`.

**Results (five perturbed starts for the AMICI routes, three for Nelder-Mead).** The data are one smooth S-shaped curve, so the problem is **poorly identified**: routes that agree to 0.0001 in the NLL (0.0179, PEtab's published value) can be 0.9 decades apart in a parameter. **Levenberg-Marquardt is the route to use**: from all five starts it ends at 0.0179 or 0.0180 in 35 to 64 evaluations and 2 to 3 s (0.05 s per evaluation); L-BFGS-B on the same AMICI gradient does so from three of five (47 to 157
evaluations) and stops at 0.0200 from one and at **1.107 from another (a bound corner)**; PEtab straight through AMICI does exactly the same, start by start, so this is the landscape and not the engine. Nelder-Mead on RoadRunner (0.005 s per evaluation) ends 0.0005 to 0.012 above the best in 744 to 931 evaluations.
`benchmarks/Rahman_MBS2016/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.6x smaller in bytes than SBML + conditions (7.0 kB against 18.2 kB) but about as large after gzip, and 2.9x larger for the estimation problem (8.8 kB against 3.0 kB): a 16-reaction model with one condition and
23 numbers is already as small as PEtab, and the Python around it (optimizer variants, solver settings) is more than the tables it replaces.**

## Perelson_Science1996

HIV-1 dynamics after a protease inhibitor (Perelson et al., Science 1996): **5 reactions among 4 species** (infected cells, total virus, infectious and non-infectious virions), one condition, 16 measurements of
log10(virus) over 7 days, one estimated noise parameter (profiled), two estimated rate constants (the clearance `c` and the death rate `delta`), three fixed.

* `antimony_modules/Virology/viral_dynamics_Perelson_Science1996.py`: the SBML's rates, with the clearance of the two kinds of virion as one loop. The observable is `log10(Virus)` as a rule and the data file holds the log10 of the measurements,
  as for Schwen. **PEtab's species `V` is `Virus` here**: with the default compartment `Default`, `V_Default` would be both the species and the compartment's volume.
* The noise is one profiled sigma on the log10 scale (`sd_task0_model0_perelson1_V`, nominal 1e5, bounded 1e-10 .. 1e10); no Levenberg-Marquardt route.

```powershell
cd problems\Perelson_Science1996
python Model_run.py --simulate Perelson             # figure in results/Perelson_Science1996/
python Model_run.py --optimize Perelson --no-fit    # the objective at PEtab's parameters: NLL -32.317
python Model_run.py --optimize PerelsonAMICI        # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: log10(virus) to 1e-8 at the nominal and at random parameters, the engine's objective equal to the reference's.
**The benchmark's own `simulations.tsv` is not a simulation at `parameters.tsv`'s nominal values** (c = 2.06, delta = 0.53, the paper's): the reference reproduces it to 6e-13 in log10 only at c = 1.8639 and delta = 0.6579, and that is where the fits end.

**Results (five perturbed starts for each route).** Every PyAntiGen run, on AMICI and on RoadRunner, ends at NLL **-33.551, 1.234 below PEtab's published -32.317** (c = 1.864, delta = 0.658): L-BFGS-B in 11 to 19 evaluations, Nelder-Mead in 61 to 102 (0.017 s per evaluation, 1 to 2 s).
PEtab straight through AMICI does so from three starts and **stops after 2 evaluations ("ABNORMAL") from the other two, at -24.9 and -18.5**: its objective has the noise parameter as a third free coordinate (started at its ML value for the starting parameters, 0.2 to 0.45 on the log10 scale);
I did not establish why the line search fails there, only that the profiled sigma does not have the problem. A PyAntiGen AMICI evaluation is 0.1 to 0.17 s against 0.04 s direct: on a model this small the fixed cost per call dominates.
`benchmarks/Perelson_Science1996/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 1.5x smaller in bytes than SBML + conditions (4.1 kB against 6.0 kB), the same after gzip, and 7.5x larger than Tellurium's clean Antimony (a 5-reaction
model has nothing to loop over); the estimation problem is 3.5x larger (8.7 kB against 2.5 kB).**

## Oliveira_NatCommun2021

COVID-19 in the interior of the State of Sao Paulo (Oliveira et al., Nat Commun 2021): **12 reactions among 9 species** (susceptible, exposed, asymptomatic, symptomatic, recovered, hospital, ICU, deaths, and the symptomatic cases counted),
one condition, 60 daily cumulative cases and 60 deaths, **a declared sigma of 1 on both counts** (so Levenberg-Marquardt is a route), 12 estimated parameters of which 10 matter. The transmission rate is **a piecewise rule of time with a fitted switch time** (`beta := piecewise(beta_0, time < t_1, beta_1)`).

* `antimony_modules/Epidemic/covid_seir_Oliveira_NatCommun2021.py`: the eleven transitions are one table and one loop; the rates PEtab states as rules (`exposed_to_symptomatic := kappa * p_symp_rate`, `hospitalized_to_deaths`, ...) stay rules. The SBML counts the symptomatic cases with a rate rule on a boundary species;
  here it is a species with a source reaction, the same ODE. The initial exposed, asymptomatic and symptomatic are fitted fractions of the population: initial assignments (`_InitialConditions.csv` for AMICI, `Update_opt_parameters` for RoadRunner).
* **`t_2` and `beta_2` are not in the model**: the only condition sets `beta_2_multiplier` to 0, which makes both branches of the SBML's second switch `beta_1`. PEtab estimates both and they change nothing (`test_what_the_conversion_relies_on_in_the_condition` checks the condition and that moving them moves nothing in the reference).
* The AMICI gradient with respect to the switch time `t_1` equals finite differences of PEtab's independent objective to 4e-6 of the largest component at a perturbed start (ratios 1.000, except three small components at 0.99, where the reference solver's own accuracy limits the difference).

```powershell
cd problems\Oliveira_NatCommun2021
python Model_run.py --simulate Oliveira               # figure in results/Oliveira_NatCommun2021/
python Model_run.py --optimize Oliveira --no-fit      # the objective at PEtab's parameters: NLL 9.623e6 (these are the published values, not a fit)
python Model_run.py --optimize OliveiraLM             # WSL: Levenberg-Marquardt on AMICI's exact Jacobian
```

Checked against PEtab: both counts to a relative 5e-9 at the nominal and at random parameters (the switch time and the initial fractions move), the engine's objective equal to the reference's. There is no `simulations.tsv` in this problem, so the independent check on the dynamics is the direct AMICI route below.

**Results (five perturbed starts: seeds 2, 3, 5, 6 and 7; seeds 1 and 4 start above the engine's failure value).** The published parameters are not a fit (NLL 9.6e6). **Levenberg-Marquardt reaches NLL 7794.673 from all five starts** (45 to 190 evaluations, 4 to 10 s). L-BFGS-B, PyAntiGen's and PEtab straight through AMICI alike, reaches 7794.9 to 7802 from three
starts and **stops at a plateau (4.58e6) from two**, the same two for both routes; Nelder-Mead on RoadRunner ends between 7810 and 16077 after 3,600 to 14,000 evaluations (0.004 s each). The best parameters are up to 4.8 decades from the published ones (the initial fractions are poorly determined by cumulative counts).
A PyAntiGen AMICI evaluation is 0.05 to 0.08 s against 0.09 to 0.10 s direct: the first time it is faster. `benchmarks/Oliveira_NatCommun2021/` holds the comparison, `fits.png` and the size comparison.
**Engine limit found here: an objective at or above 1e10 is scored as a failed evaluation.** With sigma declared 1 on counts in the thousands, the perturbed start of seeds 1 and 4 has NLL 5.9e10 and 1.4e10; L-BFGS-B was then given a zero gradient, stopped at iteration 0 and reported "converged". `Multistart.AnalyticObjective` now says so
(`tests/engine/test_failure_wall.py`); the wall itself is a constant in many places and is the same number as the sentinel of a failed evaluation, so it was not changed.
**Compression: the definition is 7.8x smaller in bytes than SBML + conditions (7.8 kB against 60.7 kB; 2.4x after gzip) and 1.9x larger than Tellurium's clean Antimony; the estimation problem is 1.06x of PEtab's tables, the measurements a tenth of PEtab's (0.8 kB against 7.5 kB).**

## Okuonghae_ChaosSolitonsFractals2020

COVID-19 in Lagos (Okuonghae and Omame, Chaos Solitons Fractals 2020): **10 reactions among 8 species**, one condition, 46 days of active and cumulative detected cases, **two estimated noise parameters (one profiled sigma per observable)**,
14 estimated model parameters.

* `antimony_modules/Epidemic/covid_seir_Okuonghae_ChaosSolitonsFractals2020.py`: the nine transitions are one table and one loop (a detection also counts one in the cumulative cases); the population and the force of infection are rules.
  The only condition sets `eps` and `delta` to 0 (the SBML has `eps = 0.8`), so their factor `(1 - eps)(1 - delta)` in the force of infection is 1 and they are not in the model (checked in a test). The initial exposed, asymptomatic
  and symptomatic are fitted numbers: initial assignments (`_InitialConditions.csv`, `Update_opt_parameters`).
* **A model parameter called `sigma`** (the rate at which the exposed become infectious) **collided with the name `sigma` that `compare_fits` reserved for a noise parameter**: the reference simulation was run without it, so a fit's `sigma` was scored at its nominal value.
  At the nominal point everything agreed (engine 401.062, reference 401.062); at a perturbed start the engine said 568 and the reference 713, and the gradients differed by a factor of two. `compare_fits` now reserves the name only when the model has no parameter of it. Zhao_QuantBiol2020 has such a parameter too;
  its scores are unchanged (checked: the same NLLs to four decimals).

```powershell
cd problems\Okuonghae_ChaosSolitonsFractals2020
python Model_run.py --simulate Okuonghae               # figure in results/Okuonghae_ChaosSolitonsFractals2020/
python Model_run.py --optimize Okuonghae --no-fit      # the objective at PEtab's parameters: NLL 401.062 (-log L 531.605)
python Model_run.py --optimize OkuonghaeAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: both counts to a relative 5e-9 at the nominal and at random parameters, the engine's objective equal to the reference's (at the nominal point and, after the fix above, at a perturbed one: 568.03083 and 568.03084), the AMICI gradient equal to finite differences of the reference to 3e-7 of the largest component.

**Results (five perturbed starts).** The published parameters (NLL 401.06) are not the optimum. **The best fits are 299.84 (PEtab straight through AMICI, start 1) and 300.10 (PyAntiGen AMICI, start 3), 101 below the published**; the other starts end elsewhere: PyAntiGen AMICI at 321.7 (start 1) and **at 544.905 from three starts after 2 evaluations**
(all 14 parameters end 3.9 decades from the published ones, apparently at a corner of the box; I did not examine it further; PEtab straight through AMICI does the same from the same three starts, in 12 to 13 evaluations, and ends at 299.8 and 322.0 from the other two). Nelder-Mead on RoadRunner is steadier but not better: 313.9 to 321.6 in 6,000 to 12,000 evaluations (0.004 s each).
This problem has several optima and a plateau at the bounds; no route finds the best one from every start. A PyAntiGen AMICI evaluation is 0.05 to 0.13 s against 0.07 to 0.09 s direct. `benchmarks/Okuonghae_ChaosSolitonsFractals2020/` holds the comparison, `fits.png` and the size comparison.
**Compression: the definition is 6.5x smaller in bytes than SBML + conditions (6.1 kB against 39.4 kB; 1.7x after gzip) and 2.3x larger than Tellurium's clean Antimony; the estimation problem is 1.4x of PEtab's tables, the measurements a sixth of PEtab's (0.8 kB against 5.0 kB).**

## Lucarelli_CellSystems2018

TGF-beta signalling through SMAD2, SMAD3 and SMAD4 to twelve target genes in hepatocytes (Lucarelli et al., Cell Systems 2018): **57 reactions among 33 species** (a combinatorial network of SMAD trimers), **16 conditions**, **65 observables**, 1,755 measurements
(594 (observable, condition, time) points have replicates, up to 18), 84 estimated parameters: 72 of the model and **12 noise parameters, one per gene observable, written as the whole `noiseFormula`**.

* `antimony_modules/Signaling/tgfb_smad_Lucarelli_CellSystems2018.py`: PEtab fixes at 0 the nine rate constants that would form or dissolve **eight of the SBML's eleven trimers**, so those eight species and 19 reactions are not in the model (`test_what_the_conversion_relies_on` checks the constants and that the SBML keeps the eight at exactly 0): **25 species and 40 reactions**.
  A trimer is named by its subunits; the three that can form are one loop over `(subunits, rate constant)` with mass-action orders and a dephosphorylation per phosphorylated kind; the 24 gene reactions are one loop over `A..L`.
* **The 65 observables are generated from the subunits each species is made of**: 12 gene expressions `log10(gene / V + 1e-6)`, `TGFbR`, and 52 immunoprecipitation fractions (pool, numerator, denominator: 47 follow the plain definition; two `ratios` variants and three formulas with a PEtab quirk, the complex `ppS2_ppS3_S4` weighing 4 where its subunits give 3, are
  handled explicitly). `test_each_observable_rule_equals_petabs_formula` compares all 65 rules with PEtab's formulas at random species values.
* The conditions start SMAD2, SMAD3 and SMAD4 at a number or at the **fitted total** (`S2tot` ...): a number and a flag per SMAD are model parameters, and the initial amount `(flag * S2tot + (1 - flag) * init_S2) * V` is an initial assignment that AMICI differentiates (the gradient with respect to `S2tot` equals finite differences).
* Tool changes: `compare_fits` and `amici_direct.py` understand a noise parameter that is the whole `noiseFormula` of an observable (grouped per observable; the direct route starts each at its ML value and counts only their points); `fit_problem` labels the sigma by every condition's loss, not the first's.

```powershell
cd problems\Lucarelli_CellSystems2018
python Model_run.py --simulate Lucarelli               # figure in results/Lucarelli_CellSystems2018/
python Model_run.py --optimize Lucarelli --no-fit      # the objective at PEtab's parameters: NLL -2273.293 (-log L 1681.606)
python Model_run.py --optimize LucarelliAMICI          # WSL: L-BFGS-B with the exact gradient (one-time AMICI compile of 16 models: tens of minutes)
```

Checked against PEtab: all 1,755 observables to 6e-8 absolute at the nominal and at random parameters, the engine's objective equal to the reference's (-2273.29 at nominal, -399.66379 against -399.66379 at a perturbed start), the AMICI gradient equal to finite differences of the reference to 5e-8 of the largest component for all 72 parameters, and the reference simulator
reproduces the benchmark's own `simulations.tsv` (653 distinct points, 2e-7).

**Results (two perturbed starts, two routes each, 1,200-evaluation budget).** The published parameters are essentially the optimum: NLL -2273.2928, and all four fits stop 0.003 to 0.005 above it, by L-BFGS-B's own tolerance, in 570 to 630 evaluations: **PyAntiGen's AMICI route at -2273.2900 and -2273.2879, PEtab straight through AMICI at -2273.2884 and -2273.2876**.
Their parameters differ from PEtab's by a median of 0.002 to 0.004 decades (at most 0.10 to 0.29). A PyAntiGen evaluation (the objective and its gradient with respect to 72 parameters over 16 conditions) takes 1.09 s against 1.6 s direct, the two running side by side. Not run: Nelder-Mead on RoadRunner (72 parameters, seconds per evaluation) and Levenberg-Marquardt (the genes' noise is estimated).
`benchmarks/Lucarelli_CellSystems2018/` holds the comparison, `fits.png` (a scatter per assay and per gene) and the size comparison. **Compression: the definition is 3.4x smaller in bytes than SBML + conditions (20.1 kB against 69.3 kB), the same after gzip, and 1.8x larger than Tellurium's clean Antimony; the estimation problem is 0.64x of PEtab's tables, the measurements 126 kB against 167 kB.**

## Liu_IFACPapersOnLine2025

Tumour growth under an oncolytic virus (Liu et al., IFAC-PapersOnLine 2025): uninfected cells grow logistically and are infected by free virus, an infected cell passes five stages and lyses, releasing virus. Two conditions (a virus-treated tumour and a control), one observable (the tumour's cells), 100 measurements (ten per time
at five times), **noise `sqrt(sigma_a^2 + (sigma_b * y)^2)` with both estimated**, nine estimated parameters. **The SBML has no species and no reactions: seven differential equations as rate rules on parameters, plus an event on the state (`U < 1e-8 -> U = 0`).**

* `antimony_modules/Oncology/oncolytic_virus_Liu_IFACPapersOnLine2025.py`: the same equations as 14 reactions (growth of six kinds of cell and the four stage changes are loops; infection uses a virion; lysis releases `beta` virions as a separate source reaction). The virus is called `Virus` (`V_Tumor` is the compartment's volume, as for Perelson). The
  noise is a rule of the model, `sigma_tumor_num`, which the loss reads as each point's sigma (`noise_variable`, added for Raia). The event is in `Modules/Events.py`: `at (U_Tumor < U_extinction): U_Tumor = 0`.
* **Two gaps in the reference simulator were found here** (`reference.py`): it read the variables of a rate rule once, after the run (the whole model is such variables, so every time point came out equal to the last); and **a condition's value for a parameter that has an initial assignment never applied** (`u_2 = 1 * 1e9` in the SBML; the control sets 0, but RoadRunner re-evaluates the assignment at every reset, so the control started with
  the virus and its curve was the treated one's). The SBML is now loaded without the initial assignments of the parameters the condition table overrides. The reference then reproduces the benchmark's own `simulations.tsv` (1e-7).
* **A PyAntiGen engine change**: the AMICI route refused any model with an event ("the schedule alone drives it"). An event that fires on the state, with no delay or priority and no mention of time, is invariant under the time rewrite and AMICI fires it natively, so `scaled_time.scale_model` now keeps such an event and still refuses the others
  (`tests/engine/test_state_event_scaled.py` in PyAntiGen). Checked where the event is in play (psi = 1e-4: the uninfected cells vanish at once): AMICI's objective and gradient equal the reference's.
* Tool change: `amici_direct.py` has a shim for a petab / sbmlmath version mismatch (`sympify_sbml` is handed an ASTNode that the installed sbmlmath refuses) that only shows for a model with an initial assignment on a parameter.

```powershell
cd problems\Liu_IFACPapersOnLine2025
python Model_run.py --simulate Liu               # figure in results/Liu_IFACPapersOnLine2025/
python Model_run.py --optimize Liu --no-fit      # the objective at PEtab's parameters: NLL 631.464 (-log L 723.357)
python Model_run.py --optimize LiuAMICI          # WSL: L-BFGS-B with the exact gradient, the noise included
```

Checked against PEtab: the tumour's cells to 7e-9 relative at the nominal and at random parameters (the noise parameters move too) and where the event is in play, the engine's objective equal to the reference's (631.464), the AMICI gradient equal to finite differences of the reference to 4e-8 of the largest component, and the reference simulator reproduces `simulations.tsv`.

**Results (five perturbed starts).** The published parameters are the optimum (NLL 631.4636). **PyAntiGen's AMICI route reaches it from four of five starts in 39 to 87 evaluations** (1 to 4 s) and stops at 682.28 from the fifth, **and PEtab straight through AMICI does the same, start by start** (once at 631.503, a line search ending early); that start is a local optimum in which the treated tumour
collapses to zero (the figure). Nelder-Mead on RoadRunner is steadier: 631.4636 to 631.77 from all five starts, in 1,000 to 2,800 evaluations (0.008 s each, 8 to 22 s). No Levenberg-Marquardt: the sigma depends on the parameters. A PyAntiGen AMICI evaluation is 0.05 to 0.09 s against 0.04 s direct.
`benchmarks/Liu_IFACPapersOnLine2025/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 1.8x smaller in bytes than SBML + conditions (6.4 kB against 11.5 kB) but 0.7x after gzip, and 6.1x larger than Tellurium's clean Antimony (seven equations need no loops to be short); the estimation problem is 2.0x the bytes of PEtab's tables.**

## Laske_PLOSComputBiol2019

Intracellular replication of an influenza A virus (Laske et al., PLoS Comput Biol 2019): attachment, endocytosis, fusion, nuclear import, transcription and replication of eight RNA segments, protein synthesis, M1 binding, export and release. 34 species, **52 reactions with non-integer stoichiometries** (8.5 M1 per RNP, a virion
made of 8/37/500/433/100/2932/40/157 molecules), 27 COPASI aliases (`ModelValue_N`) for constants. Three conditions (two multiplicities of infection and a cycloheximide block, `k_syn_P = 0`), 13 observables (log or linear scale, offsets as observable parameters), 42 measurements, **13 estimated parameters: 6 rate constants, 2 offsets and 5 noise
parameters** (`sigma_*`, and `scale_sigma_FracNucInt` whose noise is a constant times the parameter, one constant per observable).

* `antimony_modules/Virology/influenza_replication_Laske_PLOSComputBiol2019.py`: the 52 reactions as loops (two binding sites, two template RNAs, eight segments, nine proteins), the derived constants as rules, and the observables with their noise as rules (`noise_<obs>`, read by `noise_variable`). Reaction stoichiometries are passed as lists of `n species`
  tokens (bracketed terms are invalid Antimony).
* **A gap in the reference simulator was found here** (`reference.py`): the SBML reads some constants through aliases (`ModelValue_80 = k_syn_P`), initial assignments that RoadRunner evaluates from the parameter's *original* value, so the cycloheximide condition (`k_syn_P = 0`) kept protein synthesis at 64800 and the nuclear fractions came out up to 50 % too high. The reference now turns an initial
  assignment of a constant on other parameters into an assignment rule (`_sbml_for_conditions`), and reproduces the benchmark's own `simulations.tsv` for all 42 rows (3e-8).
* Tool changes: `compare_fits.score` handles a noise formula `c * noiseParameter` (profiling with residuals `r / c`, plus `ln c`) and scores a fit that carries its noise parameters with PEtab's full likelihood (`noise_model == "joint"`); the published point is put on the same footing (`profile_const`, `n/2` per profiled group) in the comparison and in the plots.
  `amici_direct.py` no longer counts noise parameters that are in the fit as profiled constants.

```powershell
cd problems\Laske_PLOSComputBiol2019
python Model_run.py --simulate Laske             # figure in results/Laske_PLOSComputBiol2019/
python Model_run.py --optimize Laske --no-fit    # the objective at PEtab's parameters (sigma 1): NLL 16.221 (-log L 315.906)
python Model_run.py --optimize LaskeAMICI        # WSL: L-BFGS-B with the exact gradient, the noise included
```

Checked against PEtab: the 13 observables to 3e-8 relative at the nominal and at random parameters (the aliases follow the fitted rate constants), the 34 rates equal to the SBML's at random states (1e-9), the log-likelihood equal to PEtab's (-315.906), the engine's objective equal to the reference's, and the AMICI gradient equal to finite
differences of the reference to 2e-7 of the largest component across all 13 parameters, the five sigmas included.

**Results (five perturbed starts and the nominal one).** With the noise parameters fitted jointly, the optimum is NLL -23.631 (PEtab's published parameters score -13.855 on the same footing, so the fit is 9.8 better: the published values were not fitted to this objective with free sigmas). **PyAntiGen's AMICI route reaches it from all six starts in 98 to 118 evaluations**
(31 to 50 s); PEtab straight through AMICI reaches it from three of five starts (seeds 2, 3, 4: 98 to 116 evaluations) and gets NaN at its second trial point from the other two (seeds 1 and 5), which it does not retry, whereas PyAntiGen's route does. Nelder-Mead on RoadRunner does not converge in 3,000 to 5,900 evaluations (-11.3 to -16.9, and +10.0 from one start): 13
parameters are too many for it here. No Levenberg-Marquardt: the sigmas are estimated parameters. A PyAntiGen AMICI evaluation is 0.31 to 0.45 s against 0.27 to 0.75 s direct.
`benchmarks/Laske_PLOSComputBiol2019/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 9.8x smaller in bytes than SBML + conditions (13.3 kB against 129.9 kB; 2.6x after gzip) and 1.6x smaller in code lines than Tellurium's clean Antimony; the estimation problem is 2.2x the bytes of PEtab's tables.**

## Lang_PLOSComputBiol2024

The G1/S and G2/M cell-cycle network of Lang et al. (PLoS Comput Biol 2024): CDK-cyclin complexes and their inhibitors (p21, p27), E2F and FOXM1 with their promoters, the APC/C with Cdh1, Cdc20 and Emi1, and the PP2A-B55 / ENSA / Greatwall switch, in a cytoplasm and a nucleus joined by the nuclear pore. **The SBML is a rule-based model written out: 124 species (each protein in every phosphorylation and binding state) and 669 mass-action
reactions.** One condition (the wild type), **16 observables** (eight proteins in the nucleus and in the cytoplasm, `offset + scale * (the species that carry the protein)`) at **600 times each (9,600 measurements)**, noise `noiseParameter1 + noiseParameter2_<protein>_<nuc|cyt> * y`, and **294 estimated parameters: 164 rate constants, 97 initial amounts (`ic_wt_*`), 8 offsets and 8 scales, and the 17 of the noise**, with Laplace priors on 11 of them.

* `antimony_modules/CellCycle/cell_cycle_Lang_PLOSComputBiol2024.py` states the network once: a table of the 74 species (named by what they are, the SBML's own name beside), **234 reactions under their rate constants that run, with the same constant, in both compartments** (a loop over `Cyt` and `Nuc`), the 71 nucleus-only promoter reactions, 14 translations (a promoter complex makes its protein in the
  cytoplasm), 10 syntheses, and **the nuclear pore as a loop over the 50 shuttling species** (100 reactions; the constants' names follow the species'). 663 reactions in all: six of the SBML's carry a constant `_rateLaw1` that is 0 and that PEtab does not mention. The SBML's volumes are in the rates (`V_Cyt`, `V_Nuc` are 1, the pore's `V_Num` is 0.009).
  `tests/test_lang.py` checks that the module's reactions are, as a multiset of (constant, reactants, products), the SBML's, and that the 124 derivatives equal the SBML's at random states. **A name clash between two families of reactions once overwrote 71 of them silently** (`kDeE2f1_0_Nuc` twice): the test counts 663 different names.
* The 124 initial amounts are PEtab parameters: `InitialConditions.csv` holds `ic_wt_<compartment>__<species>`, so AMICI differentiates through them, and `Update_opt_parameters` sets the species for RoadRunner. The fit uses a log10 coordinate for them where the lower bound is positive (PEtab's scale is linear, from 1e3 to 1e12 molecules): the same objective in other coordinates.
* **The measurement times are not on a regular grid** (164.60, 329.48, ... seconds: the frames of a movie): the solver block carries the 600 times themselves (`'times'`), and `variable_step_size` is False at the top of the settings (RoadRunner refuses explicit times with a variable step; the engine's retry then loosened the tolerances to 1e-9, an error of 1e-6).
* PEtab's published point lies on the edge of its own box: three rate constants are 0 on a log scale and one scale is 0.5 % above its bound. The fit starts at the nominal values clipped into the bounds; the reference scores the published point as it is. A `uniform` prior (two scales, inside their bounds) is a constant of the objective: `prior_terms` and `amici_direct.py` know it.
* **Three PyAntiGen engine changes** (`tests/engine/test_amici_merged_segments.py`, 9 tests; PyAntiGen's AMICI tests, 65, pass): (1) **the AMICI route cut the window at every observation time and ran each piece as its own AMICI call** (600 calls, each setting up the sensitivities of 294 parameters again: 60 to 100 s per gradient). A model with nothing clock-driven (`no_inputs`) is now one run whose output times are the
  observations' fractions of the window (`_merge_plain`; Laske's gradient still equals finite differences to 2e-7). (2) **`analytic_gradient` takes `fsa_rtol` / `fsa_atol`, tolerances for the sensitivities**: the cell cycle has sharp switches (an APC/Cdh1 complex rises 68-fold within seconds, at about 66,800 s), and at the states' 1e-8 CVODES fails its error test on the sensitivities of 294 parameters
  (status -3, a step of 1e-10 of the time) though the states are easy; at 1e-4 it integrates (about 30 s per gradient). (3) An error message that read `block['start']` of a block that has only `times`.
* Tool changes: `compare_fits.parameter_agreement` skips parameters that are 0; `amici_direct.py` fits in the spec's coordinates (so both routes fit the same variables), accepts PEtab's natural-log scale and takes `--fsa-rtol/--fsa-atol`, and its retry counter existed too late (a `NameError` when the retry ran at the start point).

```powershell
cd problems\Lang_PLOSComputBiol2024
python Model_run.py --simulate Lang               # figure in results/Lang_PLOSComputBiol2024/
python Model_run.py --optimize Lang --no-fit      # the objective at the start: NLL -11560.69 (RoadRunner: no priors)
python Model_run.py --optimize LangAMICI          # WSL: L-BFGS-B with the exact gradient, the noise and the priors included
```

Checked against PEtab: the 16 observables at 600 times to 1e-7 relative at the nominal and to 2e-8 at three random parameter sets (rate constants, initial amounts, offsets, scales and noise all move), the log-likelihood equal (2741.6964 against 2741.6965), the engine's objective at the start equal to the reference's without priors (-11560.69), and **the AMICI gradient equal to finite differences of the reference to 7e-7 of the largest component over 77 of the 294 parameters** (the noise and the priors included).

**Results.** PEtab's published parameters score NLL -11559.37 (-log L -2826.17). **PyAntiGen's AMICI route from PEtab's own point converges (32 iterations) to -17781.1, 6,222 better than the published point**: the published values are not the optimum of this objective with free noise parameters (the rate constants and initial amounts hardly move, under 0.01 decade; the offsets, scales and noise do). Thirteen of its gradient calls
failed in CVODES (status -3) and were replaced by finite differences, which is why it needed 3,796 evaluations in 4,059 s; the others took about 30 s each. **Nelder-Mead on RoadRunner** (0.39 s an evaluation) reaches -12066.1 in its 3,000-evaluation budget, not converged. **PEtab straight through AMICI** (21.8 s a call, with the same sensitivity tolerances) from the perturbed start 1 stops at 14,988.8 after 72 calls (a local optimum; 0.83 decade from PEtab's
values at the median), and **from PEtab's own point it died** when CVODES could not integrate a trial point at any tolerance of its retry ladder (the script has no finite-difference fallback). **PyAntiGen's AMICI route from the perturbed start did not finish**: the start's objective is 624,714 (the nominal point's is -11,560) and its second gradient was still inside one AMICI call after 70 minutes, when it was stopped.
Budgets are small (100 evaluations for the AMICI routes) because a gradient costs half a minute here: this is a benchmark of a problem that is hard for forward sensitivities, not a converged multistart.
`benchmarks/Lang_PLOSComputBiol2024/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 13.5x smaller in bytes than SBML + conditions (51.0 kB against 686.2 kB; 2.3x after gzip) and has 3.8x fewer code lines than Tellurium's clean Antimony (951 against 1,425); the estimation problem is 0.26x the bytes of PEtab's tables (the 9,600 measurements are 600 rows of 16 columns, not 9,600 rows of six).**

## Isensee_JCB2018

cAMP signalling to the PKA regulatory subunit RII in sensory neurons (Isensee et al., J Cell Biol 2018): forskolin makes adenylyl cyclase produce cAMP, cAMP binds the phosphorylated RII dimer and frees the catalytic subunit (Csub), IBMX blocks the phosphodiesterase that degrades cAMP, H89 blocks Csub, and four cAMP analogues (an agonist and three antagonists) compete for the binding site. The SBML has 25 species and 43 reactions; **the PyAntiGen model has 21 species and 35 reactions** (`antimony_modules/Signaling/camp_pka_Isensee_JCB2018.py`). One pre-equilibration (every input off), **123 conditions** that switch the medium's inputs on at their own times, **687 measurements of three observables** (pRII by microscope in four experiments, each with its own scale `s_pRII_<dataset>`, pRII by western blot, and the catalytic subunit by microscope), and **46 estimated parameters on log10 scales with 20 normal priors**.

* **What is not in the model, and the test that says why** (`test_what_the_conversion_relies_on_in_the_model`): the phosphorylated adenylyl cyclase (`pAC`, `pAC_Fsk`) and PDE (`pPDE`) start at 0 and the only reactions that make them have a rate constant that is 0 (`kp_AC`, `kf_PDE_Csub`): eight reactions never run, and PDE, which only they change, is the constant parameter `PDE` = 1. 4-ABnOH is a condition column (24 conditions have it on) that no rate law and no observable reads. `AC_total`, `PDE_total` and `RII2_total` are declared and read by nothing. Every compartment has volume 1.
* **The inputs are events.** PEtab writes each as an SBML rule `Fsk := Fsk_level * piecewise(0, time - Fsk_time < 0, 1)`; here the seven inputs are plain parameters (0) that an event sets at `T_PREEQUIL + time` (`Modules/Events.py`, 1e5 minutes of pre-equilibration, data times shifted by it). The conditions table is a compact CSV (levels and times); the 20 conditions that switch nothing on have no event and say `no_inputs` for AMICI.
* **One observable per dataset.** Each simulation condition belongs to one experiment, so the observable `pRII_Microscopy` with `observableParameter1 = s_pRII_<dataset>` is four rules (`pRII_Microscopy_<dataset> := s_pRII_<dataset> * signal`), the scales ordinary fitted parameters; the data file has a column per observable (replicates in further rows). **The sigma of each point is a rule of the model** (`noise_pRII_Microscopy_<dataset> := s_pRII_<dataset> * s_pRII_global * rho_pRII_Microscopy`: a product of fitted parameters, no signal in it): `noise_variable`, as for Lang and Raia. The 123 conditions compile to 13 AMICI models (`share_models`).
* **Two things the reference simulator had to learn** (`petab2pyantigen/reference.py`; all 687 simulations now agree with the benchmark's own `simulations.tsv` to 4e-9): (1) Newton's steady-state solver fails on this model (conserved totals make the Jacobian singular) and **leaves RoadRunner's conserved-moiety analysis switched on, which scrambles the order of the species' amounts** (`pAC` read as `PDE`): the first attempt "converged" at t = 1000 to a state that is not a steady state and every observable was 2.8 times too large. The reference now switches the analysis off and integrates from the initial state. (2) **A jump of the rate laws at a time of the condition** (the `piecewise` above) cannot be stepped onto by CVODE at tight tolerances (CV_TOO_MUCH_WORK in 70 of 123 conditions): the reference stops 1e-9 short of every positive time-valued condition parameter and restarts there.
* **`compare_fits` scored it wrongly until it learned this noise.** `measurements.tsv` lists `s_pRII_<dataset>` under `noiseParameters`, so the tool profiled it out as a noise parameter, though it is also the observable's scale and the sigma is a product of three fitted parameters. `signal_noise` now includes a noise formula of estimated parameters (not a single one, which is a profiled noise parameter as in Lucarelli, and not just placeholders, as in Laske): PEtab's full likelihood is scored.
* **PyAntiGen engine**: `add_reaction` now warns when a named reaction reuses a name (Antimony keeps only the last one, silently dropping the earlier; the Lang conversion once lost 71 reactions that way). No existing project triggers it.

```powershell
cd problems\Isensee_JCB2018
python Model_run.py --simulate Isensee               # figure in results/Isensee_JCB2018/
python Model_run.py --optimize Isensee --no-fit      # the objective at the start: NLL 3318.07 (RoadRunner: no priors)
python Model_run.py --optimize IsenseeAMICI          # WSL: L-BFGS-B with the exact gradient, the noise and the priors included
```

Checked against PEtab: the 687 observables to 4e-9 relative at the nominal parameters and at a random set (every estimated parameter moves by up to 0.3 decade), the log-likelihood equal to 2e-10 (-3949.37596666 against -3949.37596689), the engine's objective at the start equal to the reference's without priors (3318.07), the 21 time derivatives equal to the SBML's at random states, random parameters and random inputs, the bounds and 20 priors equal to PEtab's. 10 tests in `tests/test_isensee.py`.

**Results.** PEtab's published parameters score NLL 3320.209 (-log L 3953.829, priors included). Started at the published point (which is the optimum of this objective) every route stops at once: **PyAntiGen's AMICI route in 3 evaluations (59 s), the direct PEtab-to-AMICI route in 3 (20 s)**, and Nelder-Mead on RoadRunner (0.37 s an evaluation) ends 0.002 above it after 200. From the perturbed start 1 (every parameter times 10^U(-0.3, 0.3)) neither AMICI route converges within 400 evaluations: **PyAntiGen's is 19.0 above the published NLL after 456 evaluations (2,634 s, 5.8 s each; median shift from the published values 0.07 decade) and the direct route 31.5 above after 401 (2,787 s, 7.0 s each; 0.18 decade)**. Both are still descending: it is a slow, poorly conditioned problem (46 parameters whose log10 values span 8 decades), not a converged multistart. The first run of the AMICI route compiles 13 models (about 5 minutes); the engine reports that its pre-equilibration cache is disabled because the pre-dose state depends on the fitted parameters, so each condition integrates its own 1e5 minutes (cheap: the model is small).
`benchmarks/Isensee_JCB2018/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 3.1x smaller in bytes than SBML + conditions (21.4 kB against 67.3 kB; 1.4x after gzip) but has 1.6x more code lines than Tellurium's clean Antimony (319 against 199; the module itself is 75 code lines, the rest is the conditions table, hooks and values); the estimation problem is 0.26x the bytes of PEtab's tables (the 687 measurements are a data file a sixth the size of the table); everything is 3.6x smaller.** This is a small model with a long condition table: the saving is PEtab's SBML verbosity, not repeated structure.

## Giordano_Nature2020

SIDARTHE, the COVID-19 epidemic in Italy and the effect of the lockdown (Giordano et al., Nature Medicine 2020): the population as fractions in eight compartments (susceptible, infected, diagnosed, ailing, recognized, threatened, healed, extinct) and two counters (everybody ever diagnosed, the diagnosed who healed), 13 reactions. **Fourteen rate constants change with the measures as piecewise constants of time** (days 4, 12, 22, 28 and 38): the SBML writes each as a sum of `piecewise` terms, here each is one rule, `alpha := piecewise(alpha_0, time <= t_4, alpha_4, time <= t_22, alpha_22, time <= t_28, alpha_28)`, from a table in the module (`antimony_modules/Epidemic/sidarthe_Giordano_Nature2020.py`). One condition has data: **313 measurements of seven observables over 45 days, 43 estimated rate constants (log10, 1e-3 to 10) and seven profiled sigmas**.

* **No event is written by hand.** The engine finds the dates itself (`[events] 'pred1': 5 time discontinuity(ies) from 0 event(s) and 14 time-based piecewise rule(s)`); the dates are the fixed parameters `t_4` ... `t_38`. `test_every_rate_equals_the_sbml_at_random_states_and_in_every_piece_of_time` compares the ten derivatives with the SBML's at random states and parameters at seven times, one inside every piece (`model.setTime(day)`).
* **What is not in the model, and the test that says why**: PEtab has five conditions, but only `pred1` has measurements; the others (`pred2` ... `pred5`: less or more distancing, more tests) are predictions that differ from `pred1` only in the values from day 50 on (`alpha_50`, ..., not estimated), and the data end at day 45. Those pieces never act and are not in the model. (`pred1` sets `mu_50` = 0.08 where the SBML has 0.008: a slip in the benchmark that acts after day 50 only.) `initialTimeManual` is 0 and nothing sets it.
* **The measurement times are PEtab's own**: days 0, 1, 2, 3, **3.99**, 5, ..., 45 (the table has 3.99 where day 4 should be). The solver block carries them as `'times'` with `variable_step_size` False, as for Lang; a daily grid cannot hold 3.99.
* **Seven profiled sigmas**: PEtab estimates one `sd_<observable>` for each, so the engine has seven blocks (`k=43 parameters + 7 estimated sigma(s) = 50`), as for Okuonghae.
* **The published point is not the optimum of this objective**: with the sigmas free, every route that makes progress ends 400 to 700 NLL units below it (median shift of the parameters 0.2 decade, the largest 2 decades). The rate constants are poorly identified: 43 of them for seven smooth curves.
* **PyAntiGen engine and tools**: no change.

```powershell
cd problems\Giordano_Nature2020
python Model_run.py --simulate Giordano               # figure in results/Giordano_Nature2020/
python Model_run.py --optimize Giordano --no-fit      # the objective at the start: NLL -3188.75
python Model_run.py --optimize GiordanoAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 313 observables to 7e-9 relative at the nominal parameters and at a random set (every rate constant moves, so every piece is tested), the log-likelihood identical (-287.62776), the engine's objective at the start equal to the reference's (-3188.75), the reference equal to the benchmark's `simulations.tsv` to 7e-7. 8 tests in `tests/test_giordano.py`.

**Results** (five perturbed starts, seeds 1-5; AMICI at rtol 1e-10 / atol 1e-14). PEtab's published parameters score NLL -3188.75 (-log L -2744.62). **PyAntiGen's AMICI route ends 667, 403, 684 and 482 below the published NLL from four starts (seeds 1, 2, 3, 5; 2,400 to 2,600 evaluations, 156 to 205 s, 0.07 s each) and stops on a plateau 484 above it from the fifth**; none of the four that progress has converged (they stop at L-BFGS-B's 2,000 iterations: the valley is long, narrow and curved). **PEtab straight through AMICI** gets 674, 660 and 677 below from seeds 1 to 3 (2,400 to 2,500 evaluations, 300 s, 0.12 s each) and **plateaus 589 above from seeds 4 and 5, where the epidemic never takes off** (every observable is about 0; see the flat lines of `fits.png`). **Nelder-Mead on RoadRunner** (0.006 s an evaluation, 5,000 of them in 30 s) gets 98, 145, 228 and 190 below and 100 above, none converged. Seed 4 is the worst start for every route, seed 3 the best for both AMICI routes (684 and 677 below).
**The first run of the benchmark used AMICI's usual tolerances (rtol 1e-8, atol 1e-10) and was wrong: the states are fractions of the population (1e-6 and below), and at atol 1e-10 the AMICI gradient at a fitted point had the wrong sign for `alpha_4` (+608 per decade against -339), so the route "converged" after one L-BFGS-B iteration at NLL -3841 with a true gradient of norm about 500.** Tightening to 1e-10 / 1e-14 fixed it (`benchmarks/Giordano_Nature2020/fits_loose_tolerance/` keeps the first fits). Even tighter (1e-12 / 1e-22) is worse: AMICI fails at the first date ("CVODE returned a root after reinitialization ... initial step-size after the event too small") and the gradient comes back as zeros.
`benchmarks/Giordano_Nature2020/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 19.3x smaller in bytes than SBML + conditions (8.5 kB against 164.7 kB; 3.7x after gzip) and has 1.6x fewer code lines than Tellurium's clean Antimony (142 against 260); the estimation problem is 0.63x the bytes of PEtab's tables; everything is 8.2x smaller.** The SBML is 164 kB because it writes each of the fourteen piecewise rate constants out as a sum of `piecewise` terms.

## Fujita_SciSignal2010

EGF to EGFR, Akt and S6 in PC12 cells (Fujita et al., Science Signaling 2010): EGF binds the receptor, the bound receptor phosphorylates itself, the phosphorylated receptor activates Akt, and Akt phosphorylates the ribosomal protein S6. 9 species, 11 reactions (`antimony_modules/Signaling/egf_akt_s6_Fujita_SciSignal2010.py`); **six EGF steps (0.1 to 30 ng/mL) measured at 8 times in three observables (144 measurements), a sigma declared on every one, 19 estimated parameters on log10 scales** (twelve rate constants of the nine reactions, the receptor's turnover, the initial amounts of EGFR, Akt and S6, and one scale per observable), all between 1e-8 and 1e8.

* **EGF is a parameter of each experiment.** PEtab's rule `EGF := piecewise(EGF_rate * time + EGF_0, time <= EGF_end, 0)` is, in the six conditions with data, the constant `EGF_0` (`EGF_rate` = 0, `EGF_end` = 3600 s, the last measurement time): `Update_parameters` sets it. The ten other conditions (six pulses with `EGF_end` = 60, four ramps) have no measurements and are not in the model (`test_what_the_conversion_relies_on_in_the_conditions_and_the_sbml`).
* **A number in a rate law is a parameter**: the receptor's synthesis is `Cell * 68190 * EGFR_turnover` in the SBML, `EGFR_basal * EGFR_turnover` here (`EGFR_basal` = 68190 in the parameters file).
* **Initial amounts that are fitted parameters** (`init_EGFR` 3.7e7, `init_AKT` 0.03, `init_S6` 190): `InitialConditions.csv` holds the parameter names for AMICI, `Update_opt_parameters` sets the species for RoadRunner.
* **A sigma declared on every point** (0.01 to 0.3, from `measurements.tsv`'s `noiseParameters`): in the data file beside each measurement (`sigma_<observable>`), named as the observable's `noise_column`: 18 blocks (six steps, three observables), nothing estimated, so **Levenberg-Marquardt is a route**.
* **The benchmark's own `simulations.tsv` is not at PEtab's nominal parameters**: its values differ from the reference's by a median 0.35 % and up to 39 % (late, tiny pEGFR values), and at the SBML's own parameter values by 79 % (median). Its condition ids are `model1_data1` ... `model1_data6`. PyAntiGen, the reference (RoadRunner) and the AMICI route agree with each other (4e-6 relative, below), so the table is what is off; nothing was adjusted for it.
* **The reference differs from PyAntiGen by 2e-6 at the last time of the highest steps**: PEtab's rule switches EGF off just after 3600 s (`time <= EGF_end`) and the reference's integrator steps over the jump (pS6 at 3600 s, steps of 3, 10 and 30 ng/mL); the tests allow 5e-6 relative.
* **PyAntiGen engine and tools**: no change.

```powershell
cd problems\Fujita_SciSignal2010
python Model_run.py --simulate Fujita               # figure in results/Fujita_SciSignal2010/
python Model_run.py --optimize Fujita --no-fit      # the objective at the start: NLL -185.41
python Model_run.py --optimize FujitaAMICI          # WSL: L-BFGS-B with the exact gradient
python Model_run.py --optimize FujitaLM             # WSL: Levenberg-Marquardt (every sigma is declared)
```

Checked against PEtab: the 144 observables to 4e-6 relative at the nominal parameters and at a random set (all 19 parameters move), the log-likelihoods equal to 2e-6 (53.08387 against 53.08377), the engine's objective at the start equal to the reference's (-185.411), the nine derivatives equal to the SBML's at random states, parameters and EGF. 7 tests in `tests/test_fujita.py`.

**Results** (PEtab's published parameters score NLL -185.4109, -log L -53.084; six starts: PEtab's own point and five perturbed ones). **Levenberg-Marquardt through AMICI converges from all six: NLL -185.504 from PEtab's own point (79 evaluations, 15 s) and -185.387, -185.373, -185.353, -185.392 from four perturbed starts (74 to 200 evaluations, 11 to 21 s), and -198.908 from the fifth (146 evaluations, 18 s): 13.5 below the published NLL, in a different optimum (median shift of the parameters 0.7 decade, the largest 12.8).** Nelder-Mead on RoadRunner converges from its three starts (-184.63, -185.52, -185.33; 3,100 to 6,000 evaluations, 30 to 53 s). **L-BFGS-B is the weak route: from the nominal point and two perturbed starts it stops on "line search failed" within 0.1 of the optimum (-185.42, -185.44, -185.40), and from three perturbed starts it stops after 2 to 14 evaluations on a plateau** (NLL 9,879.17 is exactly that of a model whose output is 0 everywhere; 9,856.9; 2,686.9). **PEtab straight through AMICI does the same**: its L-BFGS-B ends at -185.55 from four starts (350 to 430 evaluations) and on the same two plateaus, 9,856.9238 and 9,879.1696, to four decimals, as PyAntiGen's. Two independent implementations stalling at the same value make these plateaus of the problem, not of a route. The AMICI gradient is right there: at the seed-1 plateau it is 0 and finite differences give 0 (-7e-4 at h = 1e-3); at the seed-5 stop it equals them to 6e-5; at a "line search failed" point (seed 2) it equals the central difference at h = 1e-4 (0.3473 against 0.3478). The failure there is most likely PyAntiGen's L-BFGS-B taking its function from RoadRunner and its gradient from AMICI, which differ by 2e-6 in the objective (the direct route, whose both come from AMICI, goes on to -185.55); not tested further. Use LM for a problem with declared sigmas.
`benchmarks/Fujita_SciSignal2010/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.2x smaller in bytes than SBML + conditions (6.5 kB against 14.3 kB; 1.1x after gzip) but has 1.5x more code lines than Tellurium's clean Antimony (91 against 61; the module itself is 29 code lines); the estimation problem is 0.74x the bytes of PEtab's tables; everything is 1.6x smaller.** A small model with nothing to compress.

## Fiedler_BMCSystBiol2016

The Raf - MEK - ERK cascade with a feedback and two inhibitors (Fiedler et al., BMC Systems Biology 2016): each kinase is activated by phosphorylation and deactivated at a constant rate, active ERK slows the activation of Raf (`k1max`, a function of time: a transient), sorafenib competes with the activation of MEK and UO126 with that of ERK. 6 species, 6 reactions (`antimony_modules/Signaling/raf_mek_erk_Fiedler_BMCSystBiol2016.py`); **3 conditions (control, sorafenib 5, UO126 30), 72 measurements of two readouts (pMEK, pERK) on four gels, 22 estimated parameters on log10 scales**: the cascade's constants and the clock of `k1max`, a scale for each gel and readout (8), and a sigma for each readout (2).

* **The SBML starts at a closed-form steady state.** Its six initial assignments (about 100 kB of the file's 137 kB) are the fixed point of the cascade without inhibitors at `k1max = k10`. Here the species start at their totals, the model is **pre-equilibrated for 1e4 hours with nothing recorded**, and an event switches on the inhibitor of the condition at its end (PEtab has it on from t = 0, and the closed form reads no inhibitor). The pre-equilibration reaches the SBML's six values to 1e-9 at the nominal parameters and at random ones (`test_the_pre_equilibration_is_the_sbml_initial_state`; 1e-15 at the nominal).
* **The clock of `k1max` is the model's own**: `clock := piecewise(0, time < t_start, time - t_start)` with `t_start` = the end of the pre-equilibration (a parameter in the parameters file that the test keeps equal to the solver's `T_PREEQUIL`), so the transient starts when the experiment does.
* **A sigma that is the product of two estimated parameters** (`noiseParameter1_pErk*noiseParameter2_pErk`, the row's `noiseParameters` naming the gel's scale and the readout's sigma): the model's own rule `noise_<readout>_<gel> := s_<readout>_<gel> * sigma_<readout>` (`noise_variable`), as for Isensee. **`compare_fits` scored it wrongly until `signal_noise` also counted a noise formula of two or more placeholders**: it profiled the gel scales and the sigmas out as noise parameters and simulated with the nominal scales.
* **Eight observables, one per readout and gel** (`pErk_20140430_gel1 := s_pErk_20140430_gel1 * pERK_Cyt` ...), the data file a column for each (replicates in further rows). The control condition has no event, so it says `no_inputs` for AMICI; without that the engine's AMICI route refuses ("the replicate has no schedule and no events to read one from") although `k1max`'s clock is a rule of the model.
* **The direct PEtab-to-AMICI route needs the problem flattened**: AMICI refuses an observable that has different observable or noise parameters at different time points of one condition (a different gel at each time). `amici_direct.py` now calls PEtab's `flatten_timepoint_specific_output_overrides` (a no-op for problems without such rows). A failed first import leaves a non-empty output directory that blocks the next ("Cannot compile to ...: not empty"): remove it.
* **`plot_fits` draws one panel per series** when one condition and readout mixes several observable-parameter sets (one per gel here); it drew one curve with the first gel's scale and the data of the other gels looked off by a factor of 10.
* **PyAntiGen engine**: no change.

```powershell
cd problems\Fiedler_BMCSystBiol2016
python Model_run.py --simulate Fiedler               # figure in results/Fiedler_BMCSystBiol2016/
python Model_run.py --optimize Fiedler --no-fit      # the objective at the start: NLL -124.747 (RoadRunner)
python Model_run.py --optimize FiedlerAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 72 observables to 2.5e-9 relative at the nominal parameters and at a random set (every constant, the clock, the scales and the sigmas move), the log-likelihood equal to 1e-9 (58.58387076 against 58.58387075), the engine's objective at the start equal to the reference's (-124.747), the six derivatives equal to the SBML's at random amounts, parameters, inhibitors and times, the reference equal to the benchmark's `simulations.tsv` to 2.5e-7, and **the AMICI gradient equal to finite differences** (3.7e-8 at a perturbed start, 1e-5 at the point seed 4 stopped at). 9 tests in `tests/test_fiedler.py`.

**Results** (PEtab's published parameters score NLL -124.7474, -log L -58.584; PEtab's own point and five perturbed starts; AMICI at rtol 1e-10 / atol 1e-14). **From PEtab's own point both AMICI routes stop at once** (20 and 30 evaluations). **From four perturbed starts (1, 2, 3, 5) both AMICI routes end within 0.0002 to 0.004 of the published NLL** (PyAntiGen's L-BFGS-B 160 to 297 evaluations, 30 to 89 s, 0.16 to 0.34 s each; the direct route 158 to 331 evaluations, 19 to 38 s, 0.1 to 0.12 s each: its function and its gradient both come from AMICI), with the parameters up to 0.5 decade from the published ones (a poorly determined cascade). **From start 4 both end at the same worse point, 30.4 above** (-94.40 and -94.38): three parameters sit on their bounds (`K_2` and one gel's scale at 1000, `K_1` at 1e-5) and the remaining gradient points out of the box: a local optimum on the boundary, found by two independent implementations. **Nelder-Mead on RoadRunner** (0.007 s an evaluation) does not converge in 3,000 evaluations (20 s): 0.43 to 0.75 above. In the perturbed fits RoadRunner reports "too much work" at t = 10,000 (the end of the pre-equilibration) for the line search's trial points a few decades away; the engine scores such a point 1e10 and the line search backs off, which makes those fits slower, not wrong.
`benchmarks/Fiedler_BMCSystBiol2016/` holds the comparison, `fits.png` (a panel for each condition, readout and gel) and the size comparison. **Compression: the definition is 18.6x smaller in bytes than SBML + conditions (7.2 kB against 133.2 kB; 2.3x after gzip) because the SBML spends 100 kB on the closed-form initial states, but it is only 1.1x smaller than Tellurium's clean Antimony in bytes and has twice the code lines (96 against 48); the estimation problem is 1.47x the bytes of PEtab's tables (this one is tiny: 72 measurements); everything is 6.8x smaller.**

## Elowitz_Nature2000

The repressilator, a synthetic oscillator of three genes that repress each other in a ring (Elowitz and Leibler, Nature 2000): each gene has an mRNA that is made under a Hill repression by the previous gene's protein, translated and degraded, and a reporter, GFP, is read out as fluorescence. 8 species, 16 reactions (`antimony_modules/GeneRegulation/repressilator_Elowitz_Nature2000.py`, written as loops over the three genes and a repression table); **one condition, the fluorescence at 58 times on a log10 scale, 21 estimated parameters on log10 scales between 1e-5 and 1e3** (the circuit's constants, eight initial amounts, the readout's background and scale, and the noise sigma, which the engine profiles out).

* **The SBML's sixteenth reaction makes GFP, not GFP_mRNA**, at the rate of a repressed promoter (the one of Y's mRNA, controlled by X): GFP_mRNA is never made and only decays from its initial amount, so GFP has two sources. It is the benchmark's model and is kept; `test_what_the_conversion_relies_on_in_the_sbml` records it and the rate test checks all sixteen laws.
* **A number in a rate law is a parameter**: the 60 in the transcription rate is the time unit (60 s), `t_unit` in the parameters file.
* **A log10 observable** is a log10 rule of the model (`fluorescence := log10(background + GFP_Cell * scale)`) and the data file holds the log10 of each measurement, as for Schwen; the single noise parameter is one profiled sigma on that scale (`k=20 parameters + 1 estimated sigma(s) = 21`, PEtab's count).
* **The eight initial amounts are fitted parameters** (`init_X_protein` ...): `InitialConditions.csv` holds their names for AMICI and `Update_opt_parameters` sets the species for RoadRunner. GFP starts at 3e-5 and the fit moves it, so **AMICI runs at rtol 1e-10 / atol 1e-14** (as for Giordano).
* **PyAntiGen tools**: `amici_direct.py` now scores a point that AMICI cannot integrate as a failed evaluation (`--fail-value`, default 1e10, zero gradient), as the engine does. At some line-search trial points CVODE cannot take its first step ("At t = 0 and h = 6.6e-20, the corrector convergence test failed"), and the script, which used to raise, died in all five perturbed runs (a Lang direct run died the same way). Engine unchanged.

```powershell
cd problems\Elowitz_Nature2000
python Model_run.py --simulate Elowitz               # figure in results/Elowitz_Nature2000/
python Model_run.py --optimize Elowitz --no-fit      # the objective at the start: NLL -152.731
python Model_run.py --optimize ElowitzAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the log10 fluorescence to 7e-8 (absolute, on that scale) at the nominal parameters and to better than 1e-5 at a random set, the log-likelihood equal to 1e-8 relative (63.2027504 against 63.2027510), the engine's objective at the start equal to the reference's (-152.731) with the reference's ML sigma (0.0718) equal to PEtab's nominal one, the eight derivatives equal to the SBML's at random amounts and parameters, the reference equal to the benchmark's `simulations.tsv` to 4.5e-6, and **the AMICI gradient equal to finite differences** (1.4e-7 at a perturbed start, 4e-4 at the nominal point where the gradient is small). 8 tests in `tests/test_elowitz.py`.

**Results** (PEtab's published parameters score NLL -152.7310; PEtab's own point and five perturbed starts). The published point is the optimum of this objective. **Every AMICI fit, PyAntiGen's and the direct route's, from every start, ends in the same optimum**: within 0.0017 below to 0.007 above the published NLL (PyAntiGen's L-BFGS-B 155 to 233 evaluations, 20 to 205 s; the direct route 139 to 447 evaluations, 22 to 215 s), with the parameters a median 0.01 to 0.04 decade from the published ones (at most 0.3): a flat optimum, not several. From PEtab's own point both stop at once (21 and 22 evaluations), 0.0003 below the published NLL because the start is clipped into the bounds (`KM` sits at 1e-5). **Nelder-Mead on RoadRunner** (0.003 s an evaluation) does not converge in 3,000 evaluations (9 s): 0.017 to 0.85 above, with one parameter up to 3.9 decades away. Some direct runs scored a trial point 1e10 (see above). PyAntiGen's slowest fit (seed 2) took 0.9 s an evaluation, 205 s in all.
`benchmarks/Elowitz_Nature2000/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 3.6x smaller in bytes than SBML + conditions (6.5 kB against 23.4 kB; 1.1x after gzip) but 2.4x LARGER than Tellurium's clean Antimony (84 code lines against 60; the module's docstring is most of it); the estimation problem is 1.6x the bytes of PEtab's tables; everything is 1.8x smaller.** A small model with nothing to compress.

## Crauste_CellSystems2017

The CD8 T-cell response to an infection (Crauste et al., Cell Systems 2017): naive cells become early effectors under the pathogen's drive, then late effectors, then memory cells; the effectors proliferate and kill the pathogen, which grows as P^2. 5 species, 12 reactions (`antimony_modules/Immunology/t_cell_response_Crauste_CellSystems2017.py`, one reaction per line: there is nothing to loop over); **one condition, 21 counts of four cell types at 8 days, a sigma given as a number in every measurement row, 12 estimated parameters on log10 scales** (bounds 1e-5 or 1e-10 to 1e3).

* **The pathogen is a modifier**: it drives the naive cells' conversion, the effectors' proliferation and its own killing without being consumed, so those reactions are custom rate laws with the pathogen only in the law. Initial amounts are fixed (8090 naive cells, 1 pathogen: `_InitialConditions.csv`).
* **The four observables are the cell types**, written as rules (`observable_Naive := Naive_Default` ...) so AMICI differentiates them; the sigmas are in the data file next to each count (`noise_column`, as for Fujita), blank where a type was not measured that day. Nothing is estimated in the noise, so Levenberg-Marquardt is a route.
* **The solution depends on the integrator tolerance**: the pathogen collapses after day 8 and the counts there move with the tolerance (EarlyEffector at day 13: 5278 at 1e-6, 6485.9 at 1e-10, 6488.7 at 1e-13, PEtab's own table 6488.5). `Solver_settings` integrates to rtol 1e-13 / atol 1e-16, as PEtab's reference does; at the default 1e-10 PyAntiGen was 4e-4 off.
* **The infection is a knife edge**: at the nominal point the pathogen is cleared just in time. Moving one parameter by 10% in the wrong direction (delta_NE, mu_PL, rho_E down; delta_EL, delta_LM, mu_EE, mu_LL, mu_N, rho_P up) makes P blow up in finite time and PEtab's RoadRunner reference fails with CV_CONV_FAILURE. Perturbed starts of 10^U(-0.3, 0.3) (seeds 1 and 3) cannot be integrated at all; the tests move every parameter by 30% in the direction that clears the pathogen sooner.

```powershell
cd problems\Crauste_CellSystems2017
python Model_run.py --simulate Crauste               # figure in results/Crauste_CellSystems2017/
python Model_run.py --optimize Crauste --no-fit      # the objective at the start: NLL 171.666
python Model_run.py --optimize CrausteAMICI          # WSL: L-BFGS-B with the exact gradient
python Model_run.py --optimize CrausteLM             # WSL: Levenberg-Marquardt
```

Checked against PEtab: the four cell types to 1e-5 relative at the nominal parameters (the reference's own tolerance) and to 1e-4 at a set with every parameter 30% off, the log-likelihood to 1.5e-9 relative (-190.96397758 against -190.96397757), the engine's objective at the start equal to the reference's score (171.666), the twelve derivatives equal to the SBML's at random amounts and parameters, the reference equal to the benchmark's `simulations.tsv` to 2e-5, and **the AMICI gradient equal to finite differences** (1.2e-6 relative at a start 30% off). 8 tests in `tests/test_crauste.py`.

**Results** (PEtab's published parameters score NLL 171.6663, and are the best any route found). From PEtab's own point every AMICI route stops at once (6 and 8 evaluations). From the perturbed starts: **seeds 1 and 3 cannot be integrated** (PyAntiGen's L-BFGS-B and LM stop with "no evaluable start"; the direct route scores the start 1e10 and stops after one evaluation). **Seeds 4 and 5: both AMICI routes end within 0.07 to 0.25 above the published NLL** (PyAntiGen 319 and 151 evaluations, 204 and 121 s; the direct route 329 and 213 evaluations, 17 and 14 s), parameters a median 0.02 to 0.07 decade away (at most 0.6). **Seed 2: both L-BFGS-B fits stop at NLL 181 to 182** (+9.5 / +10.3, 44 and 62 evaluations): the line search backs into the region where the infection blows up and the wall of 1e10 stalls it, while Nelder-Mead from the same start reaches +0.031 (2,588 evaluations, 70 s). **Nelder-Mead** (0.005 to 0.06 s an evaluation) ends 0.26 and 0.39 above from seeds 5 and 4 within its 3,000 evaluations, one parameter up to 4.1 decades away. **Levenberg-Marquardt reaches the published optimum, 171.666268, from seeds 2 and 5 in 8 s and 6 s (244 and 119 evaluations) and from PEtab's point**, but the engine reports every one of these as "not converged: no model decrease available (pred 1e-14)" and caches nothing, so no LM fit appears in the table; from seed 4 it stalls at 190.70 after 1,910 s (its log is full of AMICI warnings about infinite sensitivities).
`benchmarks/Crauste_CellSystems2017/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.1x smaller in bytes than SBML + conditions (5.3 kB against 11.1 kB; 1.1x after gzip) but 3.2x LARGER than Tellurium's clean Antimony (67 code lines against 46); the estimation problem is 3.1x the bytes of PEtab's tables (10.2 kB against 3.2 kB); everything together is 1.1x LARGER than PEtab (15.5 kB against 14.3 kB).** Twelve reactions with nothing to loop over: PyAntiGen's harness and docstrings outweigh what the SBML wastes.

## Chen_MSB2009

The ErbB signalling network of Chen et al. (Mol Syst Biol 2009): EGF and heregulin bind the receptors ErbB1 to ErbB4, which dimerise, are phosphorylated, recruit adaptors and activate the Ras / ERK and the PI3K / Akt branch. A rule-generated model: **500 species, 827 reversible mass-action reactions, a 1 MB SBML**; four ligand conditions (EGF or heregulin, two doses each), 120 phosphorylation measurements (ERK, Akt, ErbB1: ten times from 1800 s to 9000 s, a sigma given in every row), **155 estimated parameters** on log10 scales (152 rate constants and the three totals that scale the observables; 33 more rate constants are fixed at 0).

* **The module is a table** (`antimony_modules/Signaling/erbb_network_Chen_MSB2009.py`, 18 kB): every SBML law is `cyt * (kf * reactants - kr * product)`, the product its only modifier, and **107 pairs of rate constants cover the 827 reactions** (`REACTION_GROUPS`: `kf | kr : reactants>product ...`; a stoichiometry of 2 is `^2`). `test_the_reaction_table_is_the_sbmls_reactions` checks that the table and the SBML's 827 reactions are the same multiset of (forward constants, backward constant, reactants, product). Species keep PEtab's ids (`c141_Cyt`; the SBML's display names are not unique).
* **The ligand is switched on by smoothed steps**: six rules (`Step1`, `Step10Mio` ...) are 0 until a quarter-sine ramp of 0.01 s at t = 1800 s (2660 s for `StepLate`) and then a constant; `smooth_step(A, T)` writes them, `STEPS` holds the six pairs. `c1` (EGF) and `c514` (HRG) are parameters the conditions set (`Update_parameters`); `c515` and `c285` (rules equal to 0 that nothing uses) are dropped.
* **RoadRunner cannot cross the ramp.** CVODE never returns at t = 1799.99 at a tight tolerance (PEtab's RoadRunner reference died with CV_TOO_MUCH_WORK; a probe of the first step across it hangs), and the same model is integrated by AMICI, which treats the breakpoints as events, in a second for all four conditions (40 s to import and compile). `reference.py` therefore integrates a window from 1 ms before to 20 ms after each ramp at rtol 1e-4 (`_ramp_windows`, found from the `time - T` of the SBML's rules): the result agrees with AMICI to 1e-7. **The benchmark's own `simulations.tsv` differs from both by up to 2.8e-3 relative** (0.049 absolute), whatever the tolerance: the test allows 3e-3.
* **The engine needs AMICI throughout** (`Solver_settings.BACKEND = "amici"`; run from WSL / Linux): `--simulate Chen --backend amici` works; `--optimize ... --no-fit` evaluates on RoadRunner and hangs (the first evaluation of a Levenberg-Marquardt fit gives the same number on AMICI). `share_models: True` makes the four conditions, which differ in two parameter values, one compiled model instead of four (minutes each, with 155 sensitivity parameters).
* **A gradient costs ~130 s**: forward sensitivities of 500 states with respect to 155 parameters on one core (the engine; the direct route with the sparse KLU solver 139 s, with AMICI's dense default 655 s). Looser sensitivity tolerances (`fsa_rtol 1e-4`) gave nothing (129 s). So every fit here is a **budget**, not a convergence, and the routes are run side by side, one process each.

```powershell
cd problems\Chen_MSB2009
python Model_run.py --simulate Chen --backend amici    # WSL: figure in results/Chen_MSB2009_amici/
python Model_run.py --optimize ChenLM                  # WSL: Levenberg-Marquardt on AMICI
python Model_run.py --optimize ChenAMICI               # WSL: L-BFGS-B (objective on RoadRunner, gradient on AMICI)
```

Checked against PEtab: the 500 derivatives to 1e-9 at random amounts, random rate constants and times before, in and after the ramp (827 laws, the six steps included), the reference equal to AMICI's PEtab importer, **the engine's AMICI objective at the nominal point equal to the reference's** (NLL 130481.480357 against 130481.48035), and **the AMICI gradient equal to finite differences** to 5 to 6 digits on 16 parameters (AKT_t 6e5 down to kd68b 1.4e3). 8 tests in `tests/test_chen.py` and a 9th (the engine's objective, needs AMICI) that is skipped without it.

**Results** (PEtab's published parameters score NLL 130481.5: they are PEtab's nominal values and not a fit; every NLL below is PEtab's objective through AMICI, `scores_amici.json`, since RoadRunner cannot integrate these vectors). **No route converged: all end at their budget far above the optimum, which is unknown (the lowest value seen is 1047).**
* PyAntiGen, Levenberg-Marquardt on AMICI (4 h, ~40 to 44 evaluations of 330 to 360 s with nine processes running): 17954 (start 0, PEtab's point), 7425 (start 1), **6278 (start 2)**. The engine did not return from these after "INCOMPLETE: this run reached its stop time" (more than an hour; probably the post-fit simulation on RoadRunner), so the three results are recovered from the engine's progress snapshots (`recover_fits.py`; each snapshot's NLL equals LM's own).
* PyAntiGen, L-BFGS-B (RoadRunner objective, AMICI gradient): **6179** (start 0, 18 evaluations in 6.9 h), 11803 (start 1, 17), 280864 (start 2: line search failed after 14). An evaluation costs about 1,000 s: `safe_simulate` retries at ever looser tolerances at the stiff trial points the first steps (a gradient of 4e12 jumps to the bounds) reach. These two were stopped and recorded from the engine's snapshot; the RoadRunner objective equalled AMICI's to 1e-7 at those points, but at the seed-2 LM point RoadRunner gave 9842 against AMICI's 6278.
* PEtab -> AMICI directly, L-BFGS-B with the KLU solver (`--klu`, `--wall 5400`; the objective on AMICI too): **1352 from start 2 (29 calls, 190 s each)** and, in a first launch without a budget that was stopped and left no result, 1465 / 1154 / 1047 after 25 / 50 / 75 calls (8,300 / 16,200 / 22,900 s) from start 2 and 1417 after 25 calls (23,300 s) from start 0. In the re-run, starts 0 and 1 were stuck in one call for 90 minutes and returned nothing. **The direct route, with its objective on AMICI, is the best per evaluation.**
* No Nelder-Mead route (RoadRunner cannot integrate the model).
`benchmarks/Chen_MSB2009/` holds the comparison, `fits.png` (AMICI curves), `run_all_fits.sh` and the logs. **Compression: the definition is 42.8x smaller in bytes than SBML + conditions (23 kB against 1,001 kB; 4.1x after gzip) and 3.0x smaller than Tellurium's clean Antimony (405 code lines against 1,650); the estimation problem is 0.69x the bytes of PEtab's tables; everything together is 28x smaller (36 kB against 1,019 kB).** A rule-generated network is where the table pays.

## Bruno_JExpBot2016

The cleavage of beta-carotene and its products by carotenoid cleavage enzymes (Bruno et al., J Exp Bot 2016): 7 species, 6 irreversible first-order steps, each with a rate constant and a multiplier that the conditions set (`antimony_modules/Metabolism/carotenoid_cleavage_Bruno_JExpBot2016.py`). **Six conditions, each feeding one substrate (beta-carotene twice, beta-apo-10-carotenal, beta-cryptoxanthin, OH-beta-apo-10-carotenal, zeaxanthin); 77 measurements of five observables at 7 times, a sigma given as a number in every measurement row; 13 estimated parameters on log10 scales** (all bounds 1e-5 to 1e3).

* **A condition's numbers and names**: `data/Bruno_JExpBot2016_conditions.csv` is PEtab's conditions table (kept as text): an initial amount (`init_<species>`) or a multiplier is a number, or the NAME of an estimated parameter (`init_bcar1`, `init_bcar2`, `szea`, ...). `Update_parameters` sets the numbers (and the names at their start values); `Update_opt_parameters` sets the names from the fitted values at every step, on the model parameter AND on the species (RoadRunner evaluates initial assignments when the model loads). The initial amounts are initial assignments in `_InitialConditions.csv` (`bcar_Cyt,init_bcar`), so AMICI gets the dependence.
* **Each condition measures some of the five observables** (ob10, obcar, obcry, oohb10, ozea; PEtab's sixth, obio, has no data and is not in the model): `Loss_config` lists, per condition, the observables that have data (11 blocks, 77 points), the rest of the data file is blank. Sigmas are in the file next to the values (`noise_column`), so Levenberg-Marquardt is a route.
* `benchmarks/Bruno_JExpBot2016/make_data.py` writes the parameters, initial conditions, conditions and data files (`emit` handles one condition only, and writes the SBML's values for the `init_` and multiplier parameters, which every condition overrides).

```powershell
cd problems\Bruno_JExpBot2016
python Model_run.py --simulate Bruno
python Model_run.py --optimize Bruno --no-fit      # the objective at the start: NLL -117.446
python Model_run.py --optimize BrunoAMICI          # WSL: L-BFGS-B with the exact gradient
python Model_run.py --optimize BrunoLM             # WSL: Levenberg-Marquardt
```

Checked against PEtab: the 77 simulated values to 1.2e-8 relative at the nominal parameters and 4.8e-8 at a set with every parameter moved (the conditions' own amounts and `szea` included), the log-likelihood to 5e-9 relative (46.68818143 against 46.68818169), the engine's objective at the start equal to the reference's score (-117.446), the seven derivatives equal to the SBML's at random amounts, rate constants and multipliers, the reference equal to the benchmark's `simulations.tsv` to 2.4e-6, and **the AMICI gradient equal to finite differences of the reference** (9e-8 of the largest component, at a start up to 2x off, including the six fitted initial amounts and `szea`). 9 tests in `tests/test_bruno.py`.

**Results** (PEtab's published parameters score NLL -117.4464, and every AMICI route reaches exactly that, to four decimals and with the same parameters, from all six starts): PyAntiGen's **Levenberg-Marquardt in 7 to 8 evaluations and 5 s** (the first call compiles the model), **L-BFGS-B in 33 to 41 evaluations and 7 to 8 s** (0.2 s an evaluation), the direct PEtab to AMICI route in 31 to 68 evaluations and 3 to 8 s (three of its six runs end with "line search failed" at the optimum). **Nelder-Mead on RoadRunner** (0.006 s an evaluation) reaches it from seeds 1 and 2 (3,000 and 3,851 evaluations, 19 and 24 s) and **stalls from seed 3 at -104.50 (+12.9, 2,659 evaluations; two parameters 0.1 to 0.44 decade away)**: a plateau. `benchmarks/Bruno_JExpBot2016/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 1.4x smaller in bytes than SBML + conditions (7.3 kB against 10.1 kB; 0.8x after gzip, i.e. larger) but 4.3x LARGER than Tellurium's clean Antimony (100 code lines against 48); the estimation problem is 1.6x the bytes of PEtab's tables (13.5 kB against 8.5 kB); everything together is 1.1x LARGER than PEtab (20.8 kB against 18.6 kB).** Six reactions, six conditions: nothing to loop over, so the project's scaffolding outweighs the SBML's verbosity.

## Brannmark_JBC2010

Insulin signalling through the receptor, IRS1 and a feedback (Brannmark et al., J Biol Chem 2010): the receptor binds insulin, is phosphorylated, internalised and recycled; phosphorylated receptor phosphorylates IRS1; phosphorylated IRS1 activates a feedback X that speeds the receptor's dephosphorylation. 9 species, 11 reactions (`antimony_modules/Signaling/insulin_receptor_Brannmark_JBC2010.py`). **Eight conditions (six steady insulin doses, 100 nM, and two steps), every one pre-equilibrated without insulin; 43 measurements in four data series; four estimated noise parameters (one per series) and 18 estimated parameters on log10 scales.**

* **Pre-equilibration** is an untracked block of 1e6 minutes (`Solver_settings.T_PREEQUIL`), after which the insulin steps are events at `T_PREEQUIL + time` and the data times are shifted by `T_PREEQUIL`, as for Isensee. PEtab's insulin rule (`dose_1 * piecewise(0, time - time_1 < 0, 1) + dose_2 * piecewise(...)`) is `insulin := insulin_level_1 + insulin_level_2`, the two levels set by those events (a dose of 0 is no event; `Dose_0` has none and says `no_inputs`). The steady state agrees with the reference's to 2e-8 even with the slowest process, the basal uptake `k1aBasic`, at its lower bound (1e-6).
* **Observables with a scale per series**: `observableParameter1` is `k_IRP_1Step`, `k_IRSiP_1Step`, `k_IRSiP_2Step` or `k_IRSiP_DosR` depending on the experiment, so there is one rule per data series (`IR1_P_1Step`, `IRS1_P_1Step`, `IRS1_P_2Step`, `IRS1_P_DosR`), the scales ordinary fitted parameters. `Dose_100` is one replicate that serves two PEtab experiments (the time response and the dose response); `verify.compare(column_of=...)` maps a measurement row to its series.
* **Four estimated noise parameters**, one for each series, are profiled by the engine: `sigma_pool` per series and one constant `sigma_block` on every loss element, so the seven dose conditions (one point each) share `sigmaYDosR`. The engine says `4 block(s), 43 points, k=18 parameters + 4 estimated sigma(s) = 22`, and its profiled sigmas at the start are PEtab's (17.59, 2.968, 10.37, 5.156). Levenberg-Marquardt needs declared sigmas, so there is no LM route.

```powershell
cd problems\Brannmark_JBC2010
python Model_run.py --simulate Brannmark
python Model_run.py --optimize Brannmark --no-fit      # the objective at the start: NLL 80.875
python Model_run.py --optimize BrannmarkAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 43 simulated values to 2.6e-9 relative at the nominal parameters and 7e-9 at a set with every parameter moved up to 60% (and 8e-9 with `k1aBasic` at 1e-6), the log-likelihood to 5e-12 relative (-141.8892044115 against -141.8892044108), the engine's objective at the start equal to the reference's score (80.8748) on RoadRunner and on AMICI, the nine derivatives equal to the SBML's at random amounts, rate constants and insulin levels, the reference equal to the benchmark's `simulations.tsv` to 1.4e-5, and **the AMICI gradient equal to finite differences of the reference** (6e-8 of the largest component at a start up to 2x off, through the pre-equilibration and the events). 8 tests in `tests/test_brannmark.py`.

**Results** (PEtab's published parameters score NLL 80.8748): **PyAntiGen's L-BFGS-B with the exact gradient from PEtab's own point stops at it in 13 evaluations; from the five perturbed starts it ends 0.0002 to 0.024 above it** (156 to 327 evaluations, 32 to 61 s, 0.2 s an evaluation), and the direct PEtab to AMICI route ends 0.0007 to 0.020 above (186 to 332 evaluations): the two routes agree start for start, and the last few hundredths are a flat valley (up to 0.27 decade away in one to four of the 18 parameters). **Nelder-Mead on RoadRunner** (0.015 s an evaluation) ends **0.15 to 0.17 above** in 5,400 to 7,800 evaluations (78 to 114 s), with 6 to 9 parameters more than 0.1 decade and up to 2.3 decades from the published ones: the data (43 points, 22 parameters) leave directions almost flat. `benchmarks/Brannmark_JBC2010/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.2x smaller in bytes than SBML + conditions (7.4 kB against 16.1 kB; 1.2x after gzip) but 3.2x LARGER than Tellurium's clean Antimony (99 code lines against 71); the estimation problem is 2.4x the bytes of PEtab's tables (16.0 kB against 6.8 kB); everything together is 1.03x LARGER than PEtab (23.4 kB against 22.8 kB).**

## Borghans_BiophysChem1997

An IP3-driven calcium oscillator (Borghans, Dupont and Goldbeter, Biophys Chem 1997): cytosolic calcium Z, calcium in a calcium-sensitive store Y and IP3 A, with calcium-induced calcium release and a calcium feedback on the breakdown of IP3. 3 species in 2 of the SBML's 3 compartments (all of volume 1), 8 reactions (`antimony_modules/Calcium/ip3_calcium_oscillator_Borghans_BiophysChem1997.py`). **One condition, 111 measurements of one observable at irregular times, `Ca = log10(offset + Z * scale)` with normal noise on that scale and one estimated sigma; 22 estimated parameters: 19 on log10 scales (1e-3 to 1e5) and the three initial amounts on a linear one (0 to 1).**

* **The observable is a log10 rule of the model** and the data file holds the log10 of the measurements (as for Schwen); `offset` and `scale` are ordinary fitted parameters. The one sigma is profiled by the engine (`1 block(s), 111 points, k=22 parameters + 1 estimated sigma(s) = 23`); no Levenberg-Marquardt route.
* **The three initial amounts are estimated parameters** (`init_Z_state`, ...): initial assignments in `_InitialConditions.csv` for AMICI, set again in `Update_opt_parameters` for RoadRunner (as for Fujita), on a `lin` scale in `parameter_scale`.
* **The oscillator is tolerance-sensitive**: at the engine's default 1e-10 the observable is 2e-6 (relative) off PEtab's reference; `Solver_settings` integrates to rtol 1e-12 / atol 1e-14 and agrees to 5e-12. The output times are an explicit list (`variable_step_size = False`).

```powershell
cd problems\Borghans_BiophysChem1997
python Model_run.py --simulate Borghans
python Model_run.py --optimize Borghans --no-fit      # the objective at the start: NLL -253.707
python Model_run.py --optimize BorghansAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 111 values to 5e-12 relative at the nominal parameters and 2e-10 at sets with every parameter moved by up to 26%, the log-likelihood to 5e-13 relative (83.32369541251 against 83.32369541247), the engine's objective at the start equal to the reference's score (-253.707) on RoadRunner and on AMICI, the three derivatives equal to the SBML's at random amounts and parameters, the reference equal to the benchmark's `simulations.tsv` to 4.1e-5, and **the AMICI gradient equal to finite differences of the reference** (6e-5 of the largest component with a step of 1e-6 decade; a step of 1e-4 decade, the one used for the other problems, is 37% off here: the oscillator is too nonlinear for it, and the AMICI gradient is the same at rtol 1e-8 and 1e-12). 8 tests in `tests/test_borghans.py`.

**Results: the published parameters are not the optimum of this objective, and the perturbed starts do not find it.** PEtab's published point scores NLL -253.71. **From it, both L-BFGS-B routes improve by 26 to 28** (the direct PEtab to AMICI route to -281.41 in 241 evaluations and 49 s, "line search failed" at the end; PyAntiGen's to -279.94 in 704 evaluations and 101 s, converged), with the parameters at most 0.12 decade away (median 0.04): a small move of the oscillator's phase. **From the five perturbed starts (each parameter x 10^U(-0.3, 0.3)) every route ends 21 to 32 above the published point (48 to 60 above that optimum)**, in different local optima, with the parameters a median 0.12 to 1.2 decades away: PyAntiGen's L-BFGS-B -222.7, -231.1, -221.5 and -232.9 (seeds 1, 3, 4, 5: 27 to 743 evaluations, 4 to 113 s), the direct route -229.4, -225.2, -228.7, -224.6 and -226.9, **Nelder-Mead on RoadRunner -225.4, -232.0, -229.4, -224.6 and -224.3 without converging in 3,000 evaluations** (0.006 to 0.04 s each). **PyAntiGen's seed 2 has no result: L-BFGS-B's first step landed on a corner of the box (`K_par` 0.001, `Kd` 1e5, `Kf` 1e5, ...) and AMICI spent 28 minutes in one call printing "Inf value for sxdot" 8.9 million times (a 1.3 GB log, trimmed to 1.5 MB), until it was killed**; the direct route scored the same kind of point 1e10 and went on. `run_all_fits.sh` has a per-fit `timeout` now (added after the run). `benchmarks/Borghans_BiophysChem1997/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.4x smaller in bytes than SBML + conditions (5.6 kB against 13.7 kB; 1.2x after gzip) but 3.0x LARGER than Tellurium's clean Antimony (71 code lines against 50); the estimation problem is 1.4x the bytes of PEtab's tables (13.2 kB against 9.3 kB); everything together is 1.2x smaller than PEtab (18.9 kB against 23.0 kB).**

## Boehm_JProteomeRes2014

STAT5A and STAT5B phosphorylation, dimerisation and nuclear shuttling after Epo stimulation in BaF3 cells (Boehm et al., J Proteome Res 2014). 8 species in two compartments (the cytosol, volume 1.4, and the nucleus, 0.45), 9 reactions (`antimony_modules/Signaling/jak_stat5_Boehm_JProteomeRes2014.py`). **One condition, 48 measurements of three observables at 16 times (percentages of phosphorylated STAT5A and STAT5B and of total STAT5A), one estimated sigma per observable; 6 estimated rate constants on log10 scales** (1e-5 to 1e5; `ratio` and `specC17` are fixed in PEtab).

* **Volumes that are not 1**: species are amounts (substance only), concentration times volume; a rate law is a rate of change of an amount (`V_Cyt * Epo * STAT5A^2 * k_phos`, the generator turns a species in a custom law into its concentration), and the observables are ratios of cytosolic concentrations (each species over `V_Cyt`). The SBML's initial concentrations are initial assignments (`STAT5A = 207.6 * ratio`, `STAT5B = 207.6 - STAT5A`); `emit` writes the species' own value (1) times the volume, which is wrong, so `make_data.py` writes `STAT5_total * ratio * V_Cyt` and `STAT5_total * (1 - ratio) * V_Cyt` (the 207.6 is the parameter `STAT5_total`).
* **The Epo signal is a rule of time**, `Epo := Epo_0 * exp(-Epo_degradation_BaF3 * time)` (`Epo_0` = the SBML's 1.25e-7); the replicate says `no_inputs` (nothing is an input schedule: the rule is in the compiled model). Stoichiometry 2 is a repeated species in the reactant or product list.
* **Three estimated sigmas**, one per observable, are profiled by the engine (`3 block(s), 48 points, k=6 parameters + 3 estimated sigma(s) = 9`; the profiled sigmas at the start, 3.852, 6.589 and 3.152, are PEtab's); no Levenberg-Marquardt route.

```powershell
cd problems\Boehm_JProteomeRes2014
python Model_run.py --simulate Boehm
python Model_run.py --optimize Boehm --no-fit      # the objective at the start: NLL 70.113
python Model_run.py --optimize BoehmAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 48 values to 2.4e-9 relative at the nominal parameters and 3.7e-9 at sets with the six rate constants moved by up to 12% and 26%, the log-likelihood to 1e-9 relative (-138.2219977 against -138.2219979), the engine's objective at the start equal to the reference's score (70.1129) on RoadRunner and on AMICI, the eight derivatives (of the amounts) equal to the SBML's at random concentrations and rate constants, the reference equal to the benchmark's `simulations.tsv` to 2e-6 (absolute), and **the AMICI gradient equal to finite differences of the reference** (1.5e-6 of the largest component, at a start up to 40% off). 8 tests in `tests/test_boehm.py`.

**Results: every route reaches PEtab's published NLL, 70.1129, from all six starts** (seed 0 is the published point itself): PyAntiGen's L-BFGS-B with the exact gradient in 20 to 44 evaluations and 4 s (0.1 to 0.2 s an evaluation; 9 evaluations and 26 s from the published point, which includes compiling the model), the direct PEtab to AMICI route in 37 to 71 evaluations and 2 to 3 s (two of its six runs end with "line search failed" at the optimum), Nelder-Mead on RoadRunner in 238 to 1,107 evaluations and 3 to 7 s. Five of the six parameters agree with the published ones to three digits in every fit; **`k_imp_homo` is not identified** (the likelihood is flat towards its upper bound of 1e5: up to 0.27 decade from the published value, a gradient of 0), and `k_exp_hetero` sits on its lower bound, 1e-5, in every fit. `benchmarks/Boehm_JProteomeRes2014/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 1.7x smaller in bytes than SBML + conditions (6.6 kB against 11.4 kB; 1.0x after gzip) but 4.1x LARGER than Tellurium's clean Antimony (73 code lines against 46); the estimation problem is 1.5x the bytes of PEtab's tables (10.1 kB against 6.5 kB); everything together is 1.1x smaller than PEtab (16.6 kB against 17.9 kB).**

## Blasi_CellSystems2016

The acetylation of the four lysines of histone H4 (K5, K8, K12, K16; Blasi et al., Cell Systems 2016) as a network of 16 states, the subsets of acetylated lysines, with 32 reversible edges that add one lysine (`a * x_from - d * x_to`; `antimony_modules/Histone/h4_acetylation_Blasi_CellSystems2016.py`). **One condition, 252 steady-state measurements (`time = inf`: 18 replicates of 12 states, 12 of three) of 15 states, log-transformed with one estimated sigma for all; 8 estimated acetylation rates on log10 scales** (1e-12 to 1e3; the deacetylation rate `d` is fixed at 1).

* **The 32 reactions are enumerated from the state names** (`edges()`): a state is a set of lysines, an edge adds one. 25 of the SBML's 34 rate constants are assignment rules `a_k5 := a_basal`; the module keeps the seven that differ (`SPECIAL`) and the others are `a_basal` (`test_the_reaction_table_is_the_sbmls` compares the 32 sources, targets and resolved rates with the SBML's). Reactions are named `acetylate_<from>_to_<to>` (an Antimony id cannot start with a digit: `0ac`).
* **Measurements at infinity are a steady state**: `Solver_settings.T_STEADY = 1e5` is the time the model is read at, and the data rows carry it (`make_data.py` writes the natural log of the replicates; the observables are `log` rules). The reference (`reference.simulate_petab`) brings the model to its steady state for a measurement at `time = inf` (it could not before), `verify.compare` reads the last output for it, and `plot_fits.py` draws a measurement-against-model figure for a problem whose measurements are all at infinity.
* **One sigma shared by all 15 observables**, profiled by the engine (`sigma_pool` on every observable): `1 block(s), 252 points, k=8 parameters + 1 estimated sigma(s) = 9`; its ML value is 0.253, not the 0.1 of the parameter table. No Levenberg-Marquardt route.

```powershell
cd problems\Blasi_CellSystems2016
python Model_run.py --simulate Blasi
python Model_run.py --optimize Blasi --no-fit      # the objective at the start: NLL -346.131
python Model_run.py --optimize BlasiAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 252 values (log of the fractions) to 8.6e-10 relative at the nominal parameters, 3.5e-9 at sets with the eight rates moved by up to 26% and the same with the basal rate 1e4 times smaller, the log-likelihood to 1e-12 relative (642.8268965824 against 642.8268965831), the engine's objective at the start equal to the reference's score (-346.131) on RoadRunner and on AMICI, the sixteen derivatives equal to the SBML's at random fractions and rates, the reference equal to the benchmark's `simulations.tsv` to 1.9e-8 (that table has one value per observable, 16 of them with `k5k16`, which has no measurement), and **the AMICI gradient equal to finite differences of the reference** (1.7e-9 of the largest component with a step of 1e-6 decade, 2e-7 with 1e-4). 9 tests in `tests/test_blasi.py`.

**Results: every route reaches the same optimum from all six starts**, NLL -346.1315, 0.0007 below PEtab's published parameters (-346.1308), with the same parameters to every digit shown (0 of 8 more than 0.1 decade away): PyAntiGen's L-BFGS-B with the exact gradient in 20 to 29 evaluations and 4 to 5 s (0.16 to 0.23 s an evaluation; 11 evaluations and 26 s from the published point, compiling the model included), the direct PEtab to AMICI route in 9 to 29 evaluations and 1 s, Nelder-Mead on RoadRunner in 738 to 1,680 evaluations and 6 to 9 s. `benchmarks/Blasi_CellSystems2016/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 6.5x smaller in bytes than SBML + conditions (6.0 kB against 38.9 kB; 1.7x after gzip) and has 1.6x fewer code lines than Tellurium's clean Antimony (92 against 148; 1.1x more bytes, 5.96 kB against 5.29 kB); the estimation problem is 0.89x the bytes of PEtab's tables (14.9 kB against 16.7 kB); everything together is 2.7x smaller than PEtab (20.8 kB against 55.6 kB).** The module generates the network from the lysines' names: the first problem here where the pattern is what is compressed.

## Bertozzi_PNAS2020

A susceptible-infected-recovered model of the first weeks of COVID-19 in California and New York (Bertozzi et al., PNAS 2020): 3 species, 2 reactions (infection `S + I -> 2 I` at `beta_N * I * S` and recovery), `beta_N = R0_ * gamma_ / N_` (`antimony_modules/Epidemic/sir_Bertozzi_PNAS2020.py`). **Two conditions, one per state (the population is a number, I0, R0 and gamma are the NAMES of the state's estimated parameters); 22 daily counts of the confirmed infected (11 per state); the noise is an estimated standard deviation per state; 6 estimated parameters on log10 scales** (R0 1.5 to 5, gamma 0.01 to 0.2, I0 100 to 1,000 in California and 1,000 to 10,000 in New York).

* **Conditions that name estimated parameters** (as for Bruno): `data/Bertozzi_PNAS2020_conditions.csv` keeps PEtab's table as text; `Update_parameters` sets the numbers and the names at their start values, `Update_opt_parameters` sets `I0_`, `R0_` and `gamma_` of each replicate from the fitted values AND the species that start from them (`I = I0_`, `S = N_ - I0_`: initial assignments in `_InitialConditions.csv` for AMICI, set on the species for RoadRunner). The derived rate `beta_N` is a rule of the model.
* **The noise is the parameter itself** (`noiseFormula = sd_I_CA`, no `noiseParameters` column): one profiled sigma per state (`2 block(s), 22 points, k=6 parameters + 2 estimated sigma(s) = 8`; the profiled sigmas at the start, 171.5 and 638.7, are PEtab's). No Levenberg-Marquardt route. Both observables are the same species, `y_I_CA` and `y_I_NY`, each in its own condition.
* **`share_models: True`**: the two states compile to one AMICI model.

```powershell
cd problems\Bertozzi_PNAS2020
python Model_run.py --simulate Bertozzi
python Model_run.py --optimize Bertozzi --no-fit      # the objective at the start: NLL 127.648
python Model_run.py --optimize BertozziAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 22 counts to 6e-9 relative at the nominal parameters and 1.4e-8 at sets with the six parameters moved by up to 26%, the log-likelihood to 7e-10 relative, the engine's objective at the start equal to the reference's score (127.648) on RoadRunner and on AMICI, the three derivatives equal to the SBML's at random amounts and parameters, the reference equal to the benchmark's `simulations.tsv` to 1.2e-7, and **the AMICI gradient equal to finite differences of the reference** (5e-7 of the largest component with a step of 1e-6 decade; 7e-6 with 1e-4), through the hooks that set each state's I0, R0 and gamma. 8 tests in `tests/test_bertozzi.py`.

**Results: every route ends within 0.0034 NLL of PEtab's published parameters (127.6476)** from all six starts: PyAntiGen's L-BFGS-B with the exact gradient (3 evaluations from the published point; 21 to 48 evaluations and 4 s from the others), the direct PEtab to AMICI route (29 to 50 evaluations, 1 to 2 s), Nelder-Mead on RoadRunner (261 to 323 evaluations, 3 s). **The 22 points do not pin the parameters down**: from the perturbed starts the fits stop at the same NLL (within 0.003) with up to 0.2 to 0.36 decade between them in R0, gamma and I0 (1 to 4 of 6 more than 0.1 decade from the published ones): a long valley, since the counts of ten days of an exponential growth fix the growth rate, not R0, gamma and I0 separately. `benchmarks/Bertozzi_PNAS2020/` holds the comparison, `fits.png` and the size comparison. **Compression (a two-reaction model: nothing to compress): the definition is 1.5x LARGER in bytes than SBML + conditions (5.9 kB against 4.1 kB; 1.6x larger after gzip) and 9.5x larger than Tellurium's clean Antimony (75 code lines against 23); the estimation problem is 5.1x the bytes of PEtab's tables (10.3 kB against 2.0 kB); everything together is 2.7x LARGER than PEtab (16.3 kB against 6.1 kB).**

## Beer_MolBioSystems2014

The growth of a bacterial culture and the induction of a reporter by glucose (Beer et al., Mol. Biosyst. 2014): 4 species (culture, glucose, cGlu, induced reporter), 4 rates (the SBML writes each as a reaction with no reactant that is a source of one species), a lag switch `lag := piecewise(0, time - tau < 0, 1)` at a FITTED time (`antimony_modules/GeneRegulation/bacterial_induction_Beer_MolBioSystems2014.py`). **19 conditions (a strain in an experiment), each NAMING the six estimated parameters it uses (Bacmax, beta and tau of the experiment; ksyn, kdim and kdegi of the strain, shared by its experiments); 27,132 measurements (714 times, every five minutes, of two observables per condition); one estimated sigma per observable; 70 estimated parameters (+2 sigmas) on log10 scales.**

* **Conditions that name estimated parameters** (as for Bruno and Bertozzi): `data/Beer_MolBioSystems2014_conditions.csv` keeps PEtab's table as text; `Update_parameters` sets the numbers and the six names at their start values, `Update_opt_parameters` sets each replicate's six parameters AND the initial culture (`init_Bac`, an initial assignment of the SBML) from the fitted values. The lag time `tau` is one of them, so the switch moves with the fit (a rule of `time`: replicates use `no_inputs: True`).
* **Two profiled sigmas** (`2 block(s), 27132 points, k=70 parameters + 2 estimated sigma(s) = 72`; the culture's 0.03777 and the reporter's 0.02059 at the start are PEtab's). No Levenberg-Marquardt route.
* **`share_models: True`**: the 19 conditions compile to one AMICI model.

```powershell
cd problems\Beer_MolBioSystems2014
python Model_run.py --simulate Beer
python Model_run.py --optimize Beer --no-fit      # the objective at the start: NLL -97121.6
python Model_run.py --optimize BeerAMICI          # WSL: L-BFGS-B with the exact gradient (about 7 s per evaluation)
```

Checked against PEtab: all 27,132 values to 1e-7 ABSOLUTE at the nominal parameters and at two sets with the 70 parameters moved by up to 12% and 26% (the culture and the reporter start at 0, so a relative error means nothing there), the log-likelihood to 1e-10 relative (58622.914119 against 58622.914114), the engine's objective at the start (-97121.6) equal to the reference's score on RoadRunner and on AMICI, the four time derivatives equal to the SBML's at random states and parameters with the lag switch off and on, the reference equal to the benchmark's `simulations.tsv` to 2e-8, and **the AMICI gradient equal to finite differences of the reference** (3.7e-6 of the largest component with a 70-parameter central difference, from a start up to 26% away). 8 tests in `tests/test_beer.py` (about 2 minutes).

**Results (budgets, not convergence: about 7 s per evaluation for PyAntiGen, 15.7 s for the direct route, 70 parameters and 27,132 points): the published parameters are not the optimum of this objective.** L-BFGS-B with the exact gradient ends 77 to 182 NLL BELOW the published -97121.55 from all three starts (PyAntiGen: -97303.2, -97284.3, -97215.1 in 223 to 297 evaluations and 26 minutes; the direct PEtab to AMICI route: -97301.1, -97216.4, -97199.0 in 201 evaluations and 52 minutes), still decreasing when the budget ends, with up to 1.5 decade moved in the least identified parameters (7 to 21 of 70 more than 0.1 decade from the published ones). The two routes agree to 2 NLL from seed 0 and differ by 16 and 68 from seeds 2 and 1 (both still descending). **Nelder-Mead on RoadRunner (300 evaluations, 18 s) cannot move 70 parameters: it stays 50,000 NLL above** (-44,295 and -46,826): use it for small problems only. The direct route's own objective is on the joint footing (-83,735 instead of -97,301: a difference of exactly N_est/2 = 13,566); compare the "vs PEtab's" column. `benchmarks/Beer_MolBioSystems2014/` holds the comparison, `fits.png` and the size comparison; its run script takes `SEEDS`, `NM_SEEDS`, `MAX_EVALS`, `NM_EVALS` and `FIT_TIMEOUT` from the environment. **Compression: the definition is 1.2x LARGER in bytes than SBML + conditions (13.5 kB against 11.0 kB; 1.5x larger after gzip) and 14x larger than Tellurium's clean Antimony (152 code lines against 33); the estimation problem is 0.29x the bytes of PEtab's tables (614 kB against 2,141 kB; the data file is 3.5x smaller); everything together is 3.4x smaller than PEtab (627 kB against 2,152 kB).**

## Bachmann_MSB2011

Epo-induced JAK2 / STAT5 signalling with the negative feedbacks of CIS and SOCS3 in BaF3 cells (Bachmann et al., Mol. Syst. Biol. 2011): 25 species in a cytosol (0.4) and a nucleus (0.275), 36 reactions (receptor phosphorylation on two sites, SHP1, STAT5 activation and shuttling, two genes with a five-step transcription delay) (`antimony_modules/Signaling/jak_stat5_cis_socs3_Bachmann_MSB2011.py`). **36 conditions that are numbers and switches (the Epo dose, `ActD`, `CISoe`, `SOCS3oe` and four starting values; no pre-equilibration, no events); 541 measurements of 20 scaled readouts, 48 series (one per blot or experiment, each with an offset and a scale of its own), 47 on a log10 scale; 12 noise parameters; 113 estimated parameters on log10 scales and one prior (`init_EpoRJAK2`).**

* **One rule per series**: `observable_<observable>_<series>` is the log10 of PEtab's formula (`offset + scale * signal`), the data file is long (`condition,time,observable,measurement`, the log10 of the measurement; replicates at a time get their own row) and every replicate observes all 48 series, so the 36 conditions compile to one AMICI model (`share_models`). `compare(column_of=...)` maps a PEtab row to its series from the row's observable parameters.
* **Concentrations in a model of amounts**: species are amounts, rate laws are `V_Cyt * (...)` of concentrations, the readouts divide by the volume, and the starting amounts (`init_EpoRJAK2 * V_Cyt`, `init_SHP1 * (init_SHP1_multiplier * SHP1ProOE + 1) * V_Cyt`, `init_CIS_multiplier * CISEqc * CISEqcOE * V_Cyt`...) are expressions in `_InitialConditions.csv` (AMICI differentiates them) and are set on the species by `Update_parameters` / `Update_opt_parameters` (RoadRunner).
* **Mixed noise**: ten noise parameters are the whole noise of the series that share them (`sd_JAK2EpoR_au` over the two receptor blots, `sd_RNA_fold` over six qPCR series ...) and are profiled by the engine (`sigma_pool` + `sigma_block`); `sd_STAT5_au` is also the noise of the `tSTAT5` series and, plus `sd_pSTAT5_socs3oe`, of `pSTAT5` in the one condition that over-expresses SOCS3, so the 9 STAT5 series use the model's own rule `noise_<series> := sd_STAT5_au (+ SOCS3oe * sd_pSTAT5_socs3oe)` as their sigma (`noise_variable`) and those two parameters are fitted with the 101 others (103 in all). The engine prints `19 block(s), 541 points, k=103 parameters + 10 estimated sigma(s) = 113 (9 zero-cost sigma(s))`. No Levenberg-Marquardt route.
* **Tight solver tolerances** (abs 1e-14, rel 1e-12 in `Solver_settings`): the model is stiff (rate constants from 1e-3 to 1e6) and the engine's default 1e-10 leaves 5e-7 of the reference.

```powershell
cd problems\Bachmann_MSB2011
python Model_run.py --simulate Bachmann
python Model_run.py --optimize Bachmann --no-fit      # the objective at the start: NLL -949.795
python Model_run.py --optimize BachmannAMICI          # WSL: L-BFGS-B with the exact gradient and PEtab's prior
```

Checked against PEtab: the 541 values to 6.5e-13 (absolute, on the log10 scale) at the nominal parameters and 1.2e-11 at two sets with the 103 fitted parameters moved by up to 12% and 26%, the log-likelihood to 1e-13, the engine's objective at the start (-949.795) equal to the reference's score on RoadRunner and on AMICI, the 25 derivatives equal to the SBML's at random states and parameters with the switches off and on, and **the AMICI gradient equal to finite differences of the reference** (4.4e-8 of the largest component, a step of 1e-6 decade, prior included). The reference matches the benchmark's `simulations.tsv` to 2.4e-5 relative only (that file is from a looser solver; the reference's own tolerance is 1e-12). 8 tests in `tests/test_bachmann.py`. **`benchmarks/compare_fits.py` scores a problem with this mixed noise** (`profiled_noise`, `_score_mixed`): the ten profiled groups at their ML value and the other rows with their formula at the fit's parameters.

**Results: PEtab's published parameters are the optimum, and every AMICI route finds it (NLL -949.7945)** from all six starts: PyAntiGen's L-BFGS-B with the exact gradient (3 evaluations from the published point, 101 and 238 evaluations and 6 to 13 minutes from the perturbed ones, within 0.012 NLL), the direct PEtab to AMICI route (215 to 396 calls, 5 to 10 minutes, within 0.003). Three of the 103 parameters stay 0.1 to 0.28 decade from the published ones at that NLL (`EpoRCISInh`, `SOCS3Turn`, `CISRNATurn`, `offset_pSTAT5_conc`, `offset_pEpoR_dr30` in different fits): flat directions. **Nelder-Mead on RoadRunner (1,500 evaluations, 3 minutes) cannot move 103 parameters: it stays 200 and 212 NLL above.** The direct route's own objective is on the joint footing (-737.29 instead of -949.79: exactly N_est/2 = 212.5). `benchmarks/Bachmann_MSB2011/` holds the comparison, `fits.png` (model against measurement) and the size comparison. **Compression: the definition is 2.1x smaller in bytes than SBML + conditions (21.1 kB against 45.0 kB; 1.4x larger after gzip) and 3.6x larger than Tellurium's clean Antimony (309 code lines against 125); the estimation problem is 0.77x the bytes of PEtab's tables (51.6 kB against 67.0 kB; the data file and loader are 1.6x smaller than the measurement table); everything together is 1.5x smaller than PEtab (72.7 kB against 112.0 kB).**

## Armistead_CellDeathDis2024

Sphingolipid metabolism in zebrafish larvae, wild type and Hai1a deletion mutant (Armistead et al., Cell Death Dis. 2024): 4 species in one compartment (sphinganine, ceramide, sphingosine, S1P), 8 reactions (`antimony_modules/Metabolism/sphingolipid_Armistead_CellDeathDis2024.py`); the wild type has two feedbacks that the mutant lacks, written with the switch `S_on` (`k00 * (1 + S_on * alpha_cer)` and `k3 * (1 - S_on * alpha_hai1a)`). **Two conditions (a switch and four measured starting concentrations, numbers); 58 measurements (four observables at day 0 and day 2, 4 or 5 replicates each; S1P only at day 0); the noise is proportional to the signal, `sigma = sd_<observable> * <observable>`, with the four `sd` estimated; 14 estimated parameters (8 rate constants and 4 noise proportions on log10 scales, the two feedback strengths on linear ones).**

* **The noise is a rule of the model** (as for Raia): `noise_<observable> := sd_<observable> * <observable>`, read as the sigma of every point (`noise_variable`; the column is listed in `Observed_species`), so the four `sd` are fitted like the rate constants and nothing is profiled: `8 block(s), 58 points, k=14 parameters + 0 estimated sigma(s) = 14`. No Levenberg-Marquardt route.
* **Conditions are numbers**: `Update_parameters` sets `S_on` and the model parameters `init_<species>` and the species (for RoadRunner); `_InitialConditions.csv` has `init_<species> * V_Cell` for AMICI. Replicates are rows of the data file (the loader keeps them), `no_inputs: True`, `share_models`.
* **Tight tolerances** (abs 1e-14, rel 1e-12): rate constants of 1000 and a fast first step.

```powershell
cd problems\Armistead_CellDeathDis2024
python Model_run.py --simulate Armistead
python Model_run.py --optimize Armistead --no-fit      # the objective at the start: NLL -355.215
python Model_run.py --optimize ArmisteadAMICI          # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 58 values to 5e-12 at the nominal parameters and at two sets with the 14 parameters moved by up to 12% and 26%, the log-likelihood to 1e-12 relative, the engine's objective at the start (-355.215) equal to the reference's score on RoadRunner and on AMICI, the four derivatives equal to the SBML's at random states with the switch off and on, the reference equal to the benchmark's `simulations.tsv` to 4.6e-8, and **the AMICI gradient equal to finite differences of the reference** (1.4e-6 of the largest component, the two linear parameters included). 8 tests in `tests/test_armistead.py`.

**Results: the published point is the optimum (NLL -355.2146, parameters on or next to the bounds of `k0`, `k2`, `k3`, `k5`, `alpha_hai1a`), and the routes disagree on how to reach it** (17 fits, all in seconds): the exact-gradient routes reach it from 4 of 12 starts (PyAntiGen: seed 0 in 3 evaluations; the direct route: seeds 0, 1, 5), and stop elsewhere at three other points: a local optimum at -353.317 (+1.90) with `k1` on its lower bound that PyAntiGen's L-BFGS-B and the direct route both reach from seeds 2 and 3, +0.135 and +0.46 (PyAntiGen seeds 1 and 4) and +5.09 (direct, seed 4). **PyAntiGen's seed 5 stops at +81.87 after 14 evaluations**: a line-search step reached a point where the objective is 4e16 (the noise is proportional to a signal that can become tiny) and the engine scores an objective at or above 1e10 as a failed evaluation with a zero gradient, so L-BFGS-B "converges" there (the log has the warning). Nelder-Mead on RoadRunner (3,000 evaluations, 13 s) ends within 0.215 of the published value from all five starts and on it from seed 5. **The curves differ much more than the NLL does**: with data at day 0 and day 2 only, the trajectory in between is not constrained (`fits.png`: the ceramide peak between 1.1 and 2.0, a sphingosine peak of 0.6 in the Nelder-Mead fits against 0.01 elsewhere). The direct route's objective is on the same footing here (every sigma is part of the likelihood). `benchmarks/Armistead_CellDeathDis2024/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 2.9x smaller in bytes than SBML + conditions (6.1 kB against 17.7 kB; 1.1x smaller after gzip) and 3.5x larger than Tellurium's clean Antimony (78 code lines against 60); the estimation problem is 1.45x the bytes of PEtab's tables (11.9 kB against 8.2 kB: the optimizer variants, loss configuration and solver settings have no PEtab counterpart); everything together is 1.4x smaller than PEtab (18.0 kB against 26.0 kB).**

## Alkan_SciSignal2018

The DNA damage response of cancer cells to doxorubicin, gemcitabine and SN-38 (Alkan et al., Sci Signal 2018): a cell population that cycles (G1 -> S -> G2 -> two cells), is damaged by the drugs (single- and double-strand breaks), repairs or dies (delayed apoptosis, the doxorubicin route, lysis that gives the room back), and in S and in G2 phase the same signalling network of fractions (ATR, ATM, DNA-PK, Chk1, Chk2, p53, p21 and Wip1 with their mRNAs, gammaH2AX) answers the damage: 36 species in one compartment, 96 reactions (`antimony_modules/Oncology/dna_damage_response_Alkan_SciSignal2018.py`). **73 conditions (three drug levels, numbers); 1,733 measurements of twelve observables (cell counts, mRNA folds, ten scaled signals) with up to 9 replicates per time; the noise is a declared number per observable (not estimated); 44 estimated parameters (34 rate constants and probabilities and the ten scales of the readouts, all on log10 scales).**

* **The module writes the two phases once**: S and G2 phase carry the same 30 reactions (S has one more, the activation of ATR by single-strand breaks; the damage is normalised by the cells that carry it, with the G2 cells counted twice in G2). The rate laws are the SBML's text with every species replaced by `<species>_Well / V_Well` (`conc()`), so a typing error cannot hide: the test compares all 36 derivatives with the SBML's at random states, parameters (the cycle fractions included) and drug levels with SN-38 off and on (the SN-38 term is a `piecewise`).
* **Every sigma is declared** (`sigma_method: "fixed"` per observable, PEtab's `sd_*` values, none estimated): `360 block(s), 1733 points, k=44 parameters + 0 estimated sigma(s) = 44`, so **Levenberg-Marquardt is a route** (`AlkanLM`).
* **Conditions are numbers**: `Update_parameters` sets the three drug levels and the species that start above 0 (from the fixed `init_*`: the SBML's initial assignments; the same expressions are in `_InitialConditions.csv` for AMICI). Replicates are rows of the data file, `no_inputs: True`, `share_models`.
* **Tight tolerances** (abs 1e-14, rel 1e-12): at 1e-12 / 1e-10 the engine differs from the reference by 6e-9, at the tight ones by 1.6e-12.

```powershell
cd problems\Alkan_SciSignal2018
python Model_run.py --simulate Alkan
python Model_run.py --optimize Alkan --no-fit          # the objective at the start: NLL -1523.87
python Model_run.py --optimize AlkanLM                 # WSL: Levenberg-Marquardt with the exact gradient
python Model_run.py --optimize AlkanAMICI              # WSL: L-BFGS-B with the exact gradient
```

Checked against PEtab: the 1,733 values to 1.6e-12 at the nominal parameters and at a set with the 44 parameters moved by up to 26%, the log-likelihood to 6e-13 relative, the engine's objective at the start (-1523.87) equal to the reference's score, the 36 derivatives equal to the SBML's at random states, the reference equal to the benchmark's `simulations.tsv` to 1e-5, and **the AMICI gradient equal to finite differences of the reference** (4.9e-7 of the largest component at a perturbed start, the objective 2.7e-5 apart). 8 tests in `tests/test_alkan.py` (1 min 46 s).

**Results: the published point is the optimum (NLL -1523.8698), and Levenberg-Marquardt is the route that reaches it** (15 fits): from PEtab's own point every route stays there (PyAntiGen's L-BFGS-B in 3 evaluations and LM in 2; the direct route stops at the same value after 35 with "line search failed", the usual sign of a minimum). From three perturbed starts **LM converges to within 0.002 of it in 133 to 247 evaluations** (3 of 3; from start 1 it needed more than the 150 evaluations first allowed and the budget was raised to 400), while L-BFGS-B, PyAntiGen's and the direct route, spends 150 evaluations and stops +0.045 to +0.22 above (2 to 5 of the 44 parameters still more than 0.1 decade from PEtab's, **the two routes agree start by start**: +0.073 / +0.075, +0.045 / +0.095, +0.177 / +0.221). Nelder-Mead on RoadRunner (6,000 evaluations, 0.5 s each, 50 min) ends +98.5, +34.6 and +38.0 above, with 14 to 21 parameters more than 0.1 decade away. Cost: one evaluation with gradient is 5 s on PyAntiGen's AMICI (four fits in parallel), 8 to 10 s on the direct route when it has the machine to itself (170 s with three at once), 0.5 s on RoadRunner. `benchmarks/Alkan_SciSignal2018/` holds the comparison, `fits.png` and the size comparison. **Compression: the definition is 5.0x smaller in bytes than SBML + conditions (21 kB against 106 kB; 1.2x smaller after gzip), the module alone 8.1x smaller than the SBML (12.9 kB against 103.8 kB: the two phases are written once) and 1.6x larger than Tellurium's clean Antimony (324 code lines against 220); the estimation problem is 0.34x the bytes of PEtab's tables (51.7 kB against 150.3 kB: the replicates sit in 430 rows of 12 columns instead of 1,733 rows of 8); everything together is 3.5x smaller than PEtab (72.7 kB against 256.2 kB).**
