# How much does PyAntiGen compress Bertozzi_PNAS2020?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 2 reactions among 3 species (infection and recovery), 3 initial assignments (`I_ = I0_`, `S_ = N_ - I0_`, `beta_N = R0_ * gamma_ / N_`) and 5 parameters; its conditions table sets, for each of two states, the population and the names of the state's I0, R0 and gamma (4 columns). PyAntiGen's module is the 2 reactions, the rule for beta_N and the two observables; the conditions table is the same two rows, in which a name stands for an estimated parameter.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 3,974 | 101 | 101 | 955 |
| PEtab `conditions.tsv` | 100 | 3 | 3 | 90 |
| **PEtab, what is simulated: SBML + conditions** | **4,074 | 104 | 104 | 1,045** |
| Antimony from Tellurium (`sbmlToAntimony`) | 740 | 25 | 25 | 386 |
| ... without the `X is "name"` lines, annotations and notes | 623 | 23 | 23 | 321 |
| Antimony PyAntiGen generates (2 reactions, 3 rules, parameter and initial values) | 1,244 | 24 | 24 | 410 |
| PyAntiGen module: the reactions and rules (`sir_Bertozzi_PNAS2020.py`) | 2,008 | 26 | 15 | 365 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 727 | 17 | 17 | 371 |
| + conditions table (`data/*_conditions.csv`, 2 rows) | 98 | 3 | 3 | 88 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 2,312 | 35 | 25 | 516 |
| + `Experiment._build_experiment` (the 2 replicates) | 779 | 15 | 15 | 363 |
| **PyAntiGen, what is simulated: all of the above** | **5,924 | 96 | 75 | 1,703** |

In bytes PyAntiGen's definition is 1.5x larger than PEtab's (5,924 against 4,074); after gzip 1.6x larger (1,703 against 1,045). Against the Antimony Tellurium writes from the SBML (623 bytes clean) the whole PyAntiGen definition is 9.5x as large (75 against 23 code lines); the Antimony it generates is 2.0x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (8 estimated on log10 scales: R0, gamma, I0 and the standard deviation of each state; bounds, nominal values; 8 rows) | 391 | 9 | 235 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,260 | 50 | 964 | 8.34 |
| observables and noise model (two observables, the infected of each state, the noise an estimated parameter; the formulas are rules of the model, counted in A) | 145 | 3 | 104 | `Loss_config.py` (the observables and their sigma rule) | 733 | 10 | 197 | 5.06 |
| measurements | 899 | 23 | 279 | `data/*.csv` + `Data.py` | 1,320 | 33 | 468 | 1.47 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,775 | 54 | 1,135 | 14.92 |
| visualizations | 359 | 3 | 208 | `Plots.py` | 1,254 | 23 | 584 | 3.49 |
| **total** | **2,047** | **51** | **968** | | **10,342** | **170** | **3,348** | **5.05** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,038 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observable of a condition (its sigma is profiled by the engine) | `Loss_config.py`: `Bertozzi_loss_config` | 8 |
| the 6 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Bertozzi_fit` | 16 |
| the 2 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Bertozzi_data` | 4 |
| the ten simulated days and the daily output | `Solver_settings.py`: `solver_settings_Bertozzi` | 2 |

Together 45 code lines, plus the reaction module (15 code lines) and one small data file (23 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.5x larger in bytes than PEtab's (5,924 against 4,074; 1.6x larger after gzip). PEtab's SBML is 2.0x the module. The conditions table has the same two rows as PEtab's.
* **Estimation problem:** 5.05x the bytes of PEtab's tables (10,342 against 2,047). The measurement table is 899 bytes against 1,320 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 16,266 bytes against 6,121 (0.4x).
