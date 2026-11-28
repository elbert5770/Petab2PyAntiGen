# How much does PyAntiGen compress Oliveira_NatCommun2021?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 12 reactions, 9 species and 11 rules; PyAntiGen's module has the transitions as one table of eleven rows and one loop, the infection, the count of symptomatic cases (a source reaction where the SBML has a rate rule on a boundary species), the rules of the rates and the piecewise transmission. PEtab's one condition sets a parameter that makes the second switch of the transmission do nothing; it, t_2 and beta_2 are not in the model.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 60,585 | 1,441 | 1,441 | 4,653 |
| PEtab `conditions.tsv` | 77 | 2 | 2 | 83 |
| **PEtab, what is simulated: SBML + conditions** | **60,662 | 1,443 | 1,443 | 4,736** |
| Antimony from Tellurium (`sbmlToAntimony`) | 5,656 | 108 | 108 | 2,036 |
| ... without the `X is "name"` lines, annotations and notes | 4,088 | 84 | 84 | 1,209 |
| Antimony PyAntiGen generates (13 reactions, 12 rules, parameter and initial values) | 3,675 | 65 | 65 | 820 |
| PyAntiGen module: the reactions and rules (`covid_seir_Oliveira_NatCommun2021.py`) | 4,489 | 60 | 40 | 784 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 984 | 32 | 32 | 460 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,641 | 22 | 14 | 378 |
| + `Experiment._build_experiment` (the one replicate) | 642 | 14 | 14 | 311 |
| **PyAntiGen, what is simulated: all of the above** | **7,756 | 128 | 100 | 1,953** |

In bytes PyAntiGen's definition is 7.8x smaller than PEtab's (7,756 against 60,662); after gzip 2.4x (1,953 against 4,736). Against the Antimony Tellurium writes from the SBML (4,088 bytes clean) the whole PyAntiGen definition is 1.9x as large (100 against 84 code lines); the Antimony it generates is 0.9x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (12 estimated, 10 of them fitted here; bounds, scale, nominal values; 24 rows) | 806 | 25 | 345 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,407 | 49 | 1,047 | 4.23 |
| observables and noise model (two observables, sigma 1 fixed; the formulas are rules of the model, counted in A) | 252 | 3 | 125 | `Loss_config.py` (the observables and their declared sigma) | 703 | 13 | 259 | 2.79 |
| measurements | 7,489 | 121 | 640 | `data/*.csv` + `Data.py` | 818 | 65 | 464 | 0.11 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,432 | 56 | 1,112 | 13.57 |
| visualizations | 308 | 3 | 168 | `Plots.py` | 1,310 | 23 | 584 | 4.25 |
| **total** | **9,108** | **165** | **1,420** | | **9,670** | **206** | **3,466** | **1.06** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,229 bytes, 140 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Oliveira_loss_config` | 9 |
| the 10 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Oliveira_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Oliveira_data` | 2 |
| the simulated days and the output grid | `Solver_settings.py`: `solver_settings_Oliveira` | 3 |

Together 43 code lines, plus the reaction module (40 code lines) and one small data file (61 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 7.8x smaller in bytes than PEtab's (7,756 against 60,662; 2.4x after gzip). PEtab's SBML is 13.5x the module. The the one condition only sets beta_2_multiplier = 0, which the model absorbs, so it needs no table here.
* **Estimation problem:** 1.06x the bytes of PEtab's tables (9,670 against 9,108). The measurement table is 7,489 bytes against 818 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 17,426 bytes against 69,770 (4.0x).
