# How much does PyAntiGen compress Armistead_CellDeathDis2024?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 8 reactions among 4 species in one compartment and 11 parameters; its conditions table gives, for each of 2 conditions (the wild type and the Hai1a mutant), the switch `S_on` and the four starting concentrations (5 columns). The four observables (the concentrations) and their noise formulas (a proportion of the signal) are in `observables.tsv`, which part B counts on PEtab's side; PyAntiGen's module has the 8 reactions, the 4 observables and their 4 noise rules as rules of the model. The conditions table is the same 2 rows.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 17,546 | 356 | 356 | 1,953 |
| PEtab `conditions.tsv` | 167 | 3 | 3 | 145 |
| **PEtab, what is simulated: SBML + conditions** | **17,713 | 359 | 359 | 2,098** |
| Antimony from Tellurium (`sbmlToAntimony`) | 3,232 | 100 | 100 | 1,057 |
| ... without the `X is "name"` lines, annotations and notes | 1,708 | 60 | 60 | 534 |
| Antimony PyAntiGen generates (8 reactions, 8 rules, parameter and initial values) | 2,086 | 45 | 45 | 683 |
| PyAntiGen module: the reactions and rules (`sphingolipid_Armistead_CellDeathDis2024.py`) | 2,959 | 39 | 24 | 541 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 955 | 26 | 26 | 477 |
| + conditions table (`data/*_conditions.csv`, 2 rows) | 119 | 3 | 3 | 114 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,214 | 16 | 10 | 315 |
| + `Experiment._build_experiment` (the 2 replicates) | 813 | 15 | 15 | 378 |
| **PyAntiGen, what is simulated: all of the above** | **6,060 | 99 | 78 | 1,825** |

In bytes PyAntiGen's definition is 2.9x smaller than PEtab's (6,060 against 17,713); after gzip 1.1x smaller (1,825 against 2,098). Against the Antimony Tellurium writes from the SBML (1,708 bytes clean) the whole PyAntiGen definition is 3.5x as large (78 against 60 code lines); the Antimony it generates is 1.2x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (14 estimated: 8 rate constants and 4 noise proportions on log10 scales, 2 feedback strengths on linear ones; bounds, nominal values; 14 rows) | 1,068 | 15 | 373 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,551 | 59 | 1,042 | 3.32 |
| observables and noise model (4 observables and their noise formulas; both are rules of the model, counted in A) | 519 | 5 | 234 | `Loss_config.py` (the observables and their sigma rule) | 1,391 | 22 | 484 | 2.68 |
| measurements | 3,642 | 59 | 847 | `data/*.csv` + `Data.py` | 1,944 | 28 | 780 | 0.53 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,684 | 54 | 1,167 | 14.56 |
| visualizations | 2,755 | 15 | 323 | `Plots.py` | 1,355 | 24 | 613 | 0.49 |
| **total** | **8,237** | **107** | **1,919** | | **11,925** | **187** | **4,086** | **1.45** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,176 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition, each with the sigma its noise rule gives | `Loss_config.py`: `Armistead_loss_config` | 9 |
| the 14 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Armistead_fit` | 16 |
| the 2 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Armistead_data` | 3 |
| the two simulated days and the output every 0.1 day | `Solver_settings.py`: `solver_settings_Armistead` | 2 |

Together 45 code lines, plus the reaction module (24 code lines) and one small data file (19 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.9x smaller in bytes than PEtab's (6,060 against 17,713; 1.1x smaller after gzip). PEtab's SBML is 5.9x the module. The conditions table has the same 2 rows as PEtab's.
* **Estimation problem:** 1.45x the bytes of PEtab's tables (11,925 against 8,237). The measurement table is 3,642 bytes against 1,944 for the data file and its loader (PEtab repeats the observable id, the condition id and the observable and noise parameters on every row; here a replicate is a row and an observable a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 17,985 bytes against 25,950 (1.4x).
