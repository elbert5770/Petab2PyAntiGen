# How much does PyAntiGen compress Okuonghae_ChaosSolitonsFractals2020?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 10 reactions, 9 species and 2 rules; PyAntiGen's module has the nine transitions as one table and one loop, the infection, and the two rules (the population and the force of infection). PEtab's one condition sets eps and delta to 0, which makes their factor in the force of infection 1: they are not in the model.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 39,366 | 934 | 934 | 2,711 |
| PEtab `conditions.tsv` | 52 | 2 | 2 | 59 |
| **PEtab, what is simulated: SBML + conditions** | **39,418 | 936 | 936 | 2,770** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,911 | 77 | 77 | 964 |
| ... without the `X is "name"` lines, annotations and notes | 2,691 | 72 | 72 | 866 |
| Antimony PyAntiGen generates (10 reactions, 4 rules, parameter and initial values) | 2,397 | 46 | 46 | 598 |
| PyAntiGen module: the reactions and rules (`covid_seir_Okuonghae_ChaosSolitonsFractals2020.py`) | 3,645 | 48 | 29 | 652 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 604 | 25 | 25 | 381 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,202 | 14 | 7 | 307 |
| + `Experiment._build_experiment` (the one replicate) | 642 | 14 | 14 | 310 |
| **PyAntiGen, what is simulated: all of the above** | **6,093 | 101 | 75 | 1,670** |

In bytes PyAntiGen's definition is 6.5x smaller than PEtab's (6,093 against 39,418); after gzip 1.7x (1,670 against 2,770). Against the Antimony Tellurium writes from the SBML (2,691 bytes clean) the whole PyAntiGen definition is 2.3x as large (75 against 72 code lines); the Antimony it generates is 0.9x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (16 estimated: 14 of the model, 2 noise; bounds, scale, nominal values; 16 rows) | 801 | 17 | 306 | `Optimizer_settings.py` (nominal values are in the parameters file) | 2,991 | 44 | 998 | 3.73 |
| observables and noise model (two observables, one estimated sigma each; the formulas are rules of the model, counted in A) | 274 | 3 | 133 | `Loss_config.py` (the observables; their sigmas are profiled) | 706 | 10 | 221 | 2.58 |
| measurements | 4,985 | 93 | 567 | `data/*.csv` + `Data.py` | 806 | 51 | 465 | 0.16 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,437 | 56 | 1,125 | 13.58 |
| visualizations | 301 | 3 | 180 | `Plots.py` | 1,259 | 22 | 576 | 4.18 |
| **total** | **6,614** | **129** | **1,328** | | **9,199** | **183** | **3,385** | **1.39** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,056 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Okuonghae_loss_config` | 7 |
| the 14 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Okuonghae_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Okuonghae_data` | 2 |
| the simulated days and the output grid | `Solver_settings.py`: `solver_settings_Okuonghae` | 3 |

Together 41 code lines, plus the reaction module (29 code lines) and one small data file (47 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 6.5x smaller in bytes than PEtab's (6,093 against 39,418; 1.7x after gzip). PEtab's SBML is 10.8x the module. The the one condition only switches off two interventions, which the model absorbs, so it needs no table here.
* **Estimation problem:** 1.39x the bytes of PEtab's tables (9,199 against 6,614). The measurement table is 4,985 bytes against 806 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 15,292 bytes against 46,032 (3.0x).
