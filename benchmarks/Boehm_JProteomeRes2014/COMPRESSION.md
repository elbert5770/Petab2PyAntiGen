# How much does PyAntiGen compress Boehm_JProteomeRes2014?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 9 reactions among 8 species in 2 compartments, each rate law written out in MathML, 2 initial assignments and a rule of time. There is nothing to loop over: the module states the nine reactions one by one, so it can only be smaller by dropping the SBML's verbosity. The one condition has no column and needs no table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 11,338 | 290 | 290 | 1,788 |
| PEtab `conditions.tsv` | 50 | 2 | 2 | 55 |
| **PEtab, what is simulated: SBML + conditions** | **11,388 | 292 | 292 | 1,843** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,223 | 68 | 68 | 950 |
| ... without the `X is "name"` lines, annotations and notes | 1,604 | 46 | 46 | 679 |
| Antimony PyAntiGen generates (9 reactions, 4 rules, parameter and initial values) | 2,693 | 43 | 43 | 741 |
| PyAntiGen module: the reactions and rules (`jak_stat5_Boehm_JProteomeRes2014.py`) | 4,396 | 50 | 31 | 716 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 776 | 22 | 22 | 483 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 696 | 11 | 6 | 219 |
| + `Experiment._build_experiment` (the one replicate) | 698 | 14 | 14 | 345 |
| **PyAntiGen, what is simulated: all of the above** | **6,566 | 97 | 73 | 1,783** |

In bytes PyAntiGen's definition is 1.7x smaller than PEtab's (6,566 against 11,388); after gzip 1.0x (1,783 against 1,843). Against the Antimony Tellurium writes from the SBML (1,604 bytes clean) the whole PyAntiGen definition is 4.1x as large (73 against 46 code lines); the Antimony it generates is 1.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (six estimated rate constants on log10 scales and three noise parameters, two fixed ones; bounds, nominal values; 11 rows) | 765 | 12 | 362 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,089 | 48 | 913 | 4.04 |
| observables and noise model (three observables, one estimated sigma each; the formulas are rules of the model, counted in A) | 615 | 4 | 223 | `Loss_config.py` (the observables; their sigmas are in the data file) | 681 | 10 | 237 | 1.11 |
| measurements | 4,396 | 49 | 800 | `data/*.csv` + `Data.py` | 1,290 | 21 | 675 | 0.29 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,710 | 59 | 1,244 | 14.66 |
| visualizations | 510 | 4 | 236 | `Plots.py` | 1,306 | 23 | 621 | 2.56 |
| **total** | **6,539** | **82** | **1,763** | | **10,076** | **161** | **3,690** | **1.54** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,008 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables (their three sigmas are profiled by the engine) | `Loss_config.py`: `Boehm_loss_config` | 7 |
| the 6 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Boehm_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Boehm_data` | 2 |
| the simulated time and the output times (explicit: the 16 times are irregular) | `Solver_settings.py`: `solver_settings_Boehm` | 5 |

Together 43 code lines, plus the reaction module (31 code lines) and one small data file (17 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.7x smaller in bytes than PEtab's (6,566 against 11,388; 1.0x after gzip). PEtab's SBML is 2.6x the module. The one condition has no column, so it needs no table here.
* **Estimation problem:** 1.54x the bytes of PEtab's tables (10,076 against 6,539). The measurement table is 4,396 bytes against 1,290 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 16,642 bytes against 17,927 (1.1x).
