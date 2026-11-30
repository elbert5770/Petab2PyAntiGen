# How much does PyAntiGen compress Crauste_CellSystems2017?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 12 reactions among 5 species (four cell types and the pathogen), each written out with its own rate law and the pathogen as a modifier. There is nothing to loop over: the module states the twelve reactions one by one, so it can only be smaller by dropping the SBML's verbosity. The one condition has no column and needs no table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 11,008 | 283 | 283 | 1,692 |
| PEtab `conditions.tsv` | 50 | 2 | 2 | 55 |
| **PEtab, what is simulated: SBML + conditions** | **11,058 | 285 | 285 | 1,747** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,374 | 71 | 71 | 989 |
| ... without the `X is "name"` lines, annotations and notes | 1,673 | 46 | 46 | 685 |
| Antimony PyAntiGen generates (12 reactions, 4 rules, parameter and initial values) | 2,397 | 40 | 40 | 629 |
| PyAntiGen module: the reactions and rules (`t_cell_response_Crauste_CellSystems2017.py`) | 3,271 | 41 | 27 | 647 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 573 | 20 | 20 | 391 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 803 | 11 | 6 | 221 |
| + `Experiment._build_experiment` (the one replicate) | 642 | 14 | 14 | 315 |
| **PyAntiGen, what is simulated: all of the above** | **5,289 | 86 | 67 | 1,594** |

In bytes PyAntiGen's definition is 2.1x smaller than PEtab's (5,289 against 11,058); after gzip 1.1x (1,594 against 1,747). Against the Antimony Tellurium writes from the SBML (1,673 bytes clean) the whole PyAntiGen definition is 3.2x as large (67 against 46 code lines); the Antimony it generates is 1.4x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (12 estimated, all log10, bounds 1e-5 or 1e-10 to 1e3; 12 rows) | 729 | 13 | 324 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,554 | 56 | 934 | 4.88 |
| observables and noise model (four observables, a sigma in every measurement row; the formulas are rules of the model, counted in A) | 422 | 5 | 162 | `Loss_config.py` (the observables; their sigmas are in the data file) | 713 | 11 | 254 | 1.69 |
| measurements | 1,162 | 22 | 339 | `data/*.csv` + `Data.py` | 966 | 13 | 424 | 0.83 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,600 | 52 | 1,054 | 14.23 |
| visualizations | 682 | 5 | 258 | `Plots.py` | 1,379 | 25 | 637 | 2.02 |
| **total** | **3,248** | **58** | **1,225** | | **10,212** | **157** | **3,303** | **3.14** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,254 bytes, 139 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Crauste_loss_config` | 8 |
| the 12 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Crauste_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Crauste_data` | 2 |
| the simulated days and the output grid | `Solver_settings.py`: `solver_settings_Crauste` | 2 |

Together 41 code lines, plus the reaction module (27 code lines) and one small data file (9 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.1x smaller in bytes than PEtab's (5,289 against 11,058; 1.1x after gzip). PEtab's SBML is 3.4x the module. The one condition has no column, so it needs no table here.
* **Estimation problem:** 3.14x the bytes of PEtab's tables (10,212 against 3,248). The measurement table is 1,162 bytes against 966 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 15,501 bytes against 14,306 (0.9x).
