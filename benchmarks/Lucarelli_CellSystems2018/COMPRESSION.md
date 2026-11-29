# How much does PyAntiGen compress Lucarelli_CellSystems2018?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 57 reactions and 33 species; PyAntiGen's module has 40 reactions and 25 species: eight of the SBML's eleven SMAD trimers are never populated (PEtab fixes their formation constants at 0) and are left out; what remains is loops over the SMAD2 and SMAD3 monomers, the three complexes with their dephosphorylations, and twelve genes. The 65 observables are generated from the subunits each species is made of (the SBML writes each formula out). The 16 conditions of PEtab (six columns) are 16 rows of seven columns here: the dose, and for each SMAD a number and a flag that says "the fitted total".

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 68,672 | 1,791 | 1,791 | 4,583 |
| PEtab `conditions.tsv` | 634 | 17 | 17 | 186 |
| **PEtab, what is simulated: SBML + conditions** | **69,306 | 1,808 | 1,808 | 4,769** |
| Antimony from Tellurium (`sbmlToAntimony`) | 12,602 | 304 | 304 | 3,569 |
| ... without the `X is "name"` lines, annotations and notes | 10,902 | 234 | 234 | 2,957 |
| Antimony PyAntiGen generates (40 reactions, 65 rules, parameter and initial values) | 26,325 | 261 | 261 | 3,148 |
| PyAntiGen module: the reactions and rules (`tgfb_smad_Lucarelli_CellSystems2018.py`) | 12,996 | 142 | 114 | 2,247 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 3,739 | 132 | 132 | 1,470 |
| + conditions table (`data/*_conditions.csv`, 16 rows) | 652 | 17 | 17 | 185 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,973 | 27 | 17 | 471 |
| + `Experiment._build_experiment` (the loop over conditions) | 737 | 15 | 15 | 349 |
| **PyAntiGen, what is simulated: all of the above** | **20,097 | 333 | 295 | 4,722** |

In bytes PyAntiGen's definition is 3.4x smaller than PEtab's (20,097 against 69,306); after gzip 1.0x (4,722 against 4,769). Against the Antimony Tellurium writes from the SBML (10,902 bytes clean) the whole PyAntiGen definition is 1.8x as large (295 against 234 code lines); the Antimony it generates is 2.4x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (84 estimated, 12 of them noise; 33 fixed; bounds, scale, nominal values; 117 rows) | 6,500 | 118 | 1,811 | `Optimizer_settings.py` (nominal values are in the parameters file) | 4,354 | 57 | 1,227 | 0.67 |
| observables and noise model (65 observables: 53 declared sigmas, 12 estimated; the formulas are rules of the model, counted in A) | 14,132 | 66 | 1,066 | `Loss_config.py` (the observables of a condition and their sigma) | 1,795 | 21 | 637 | 0.13 |
| measurements | 167,309 | 1,756 | 21,820 | `data/*.csv` + `Data.py` | 125,916 | 1,769 | 18,625 | 0.75 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,481 | 70 | 1,588 | 17.71 |
| visualizations | 28,924 | 156 | 1,998 | `Plots.py` | 1,854 | 30 | 811 | 0.06 |
| **total** | **217,118** | **2,109** | **26,837** | | **138,400** | **1,947** | **22,888** | **0.64** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,975 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Lucarelli_loss_config` | 9 |
| the 72 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Lucarelli_fit` | 16 |
| what distinguishes the 16 conditions | `Update_parameters.py`: `update_Lucarelli`; `Update_opt_parameters.py`: `update_opt_Lucarelli` | 14 |
| one replicate per condition | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Lucarelli_data` | 7 |
| the simulated minutes and the output grid | `Solver_settings.py`: `solver_settings_Lucarelli` | 8 |

Together 69 code lines, plus the reaction module (114 code lines) and two small data files (17 + 1756 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 3.4x smaller in bytes than PEtab's (20,097 against 69,306; 1.0x after gzip). PEtab's SBML is 5.3x the module. The conditions table is a little larger: seven columns for 16 rows against six.
* **Estimation problem:** 0.64x the bytes of PEtab's tables (138,400 against 217,118). The measurement table is 167,309 bytes against 125,916 for the data file and its loader (PEtab repeats the observable id and the condition id and a dataset id on every row; here the long file keeps the observable, condition and time). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 158,497 bytes against 286,424 (1.8x).
