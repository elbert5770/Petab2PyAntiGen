# How much does PyAntiGen compress Brannmark_JBC2010?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 11 reactions among 9 species, a rule for the insulin input (two `piecewise(0, time - insulin_time_k < 0, 1)` steps) and 20 parameters; its conditions table gives, in each of eight conditions, the dose and the time of the two steps, and every measurement names the condition without insulin as its pre-equilibration. PyAntiGen's module is the 11 reactions, the insulin rule over two levels and the four data series (three observables, one of them with two scales); the same eight rows are a conditions table, an event applies each step after a pre-equilibration block (`Events.py`, `Solver_settings.py`).

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 15,592 | 400 | 400 | 2,498 |
| PEtab `conditions.tsv` | 459 | 9 | 9 | 167 |
| **PEtab, what is simulated: SBML + conditions** | **16,051 | 409 | 409 | 2,665** |
| Antimony from Tellurium (`sbmlToAntimony`) | 3,028 | 95 | 95 | 1,350 |
| ... without the `X is "name"` lines, annotations and notes | 2,325 | 71 | 71 | 1,011 |
| Antimony PyAntiGen generates (11 reactions, 5 rules, parameter and initial values) | 2,374 | 56 | 56 | 850 |
| PyAntiGen module: the reactions and rules (`insulin_receptor_Brannmark_JBC2010.py`) | 3,841 | 46 | 31 | 731 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 953 | 32 | 32 | 587 |
| + conditions table (`data/*_conditions.csv`, 8 rows) | 266 | 9 | 9 | 117 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`: the two insulin steps) | 1,506 | 19 | 11 | 400 |
| + `Experiment._build_experiment` (the 8 replicates) | 846 | 16 | 16 | 405 |
| **PyAntiGen, what is simulated: all of the above** | **7,412 | 122 | 99 | 2,240** |

In bytes PyAntiGen's definition is 2.2x smaller than PEtab's (7,412 against 16,051); after gzip 1.2x (2,240 against 2,665). Against the Antimony Tellurium writes from the SBML (2,325 bytes clean) the whole PyAntiGen definition is 3.2x as large (99 against 71 code lines); the Antimony it generates is 1.0x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (22 estimated on log10 scales: 14 rate constants, four scales, four noise parameters; bounds, nominal values; 22 rows) | 1,394 | 23 | 508 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,791 | 62 | 1,017 | 2.72 |
| observables and noise model (3 observables with a scale and a noise parameter per series; the formulas are rules of the model, counted in A; the noise parameters are in Loss_config and Optimizer_settings) | 378 | 4 | 167 | `Loss_config.py` (the observables and their sigma rule) | 1,671 | 23 | 534 | 4.42 |
| measurements | 4,236 | 44 | 540 | `data/*.csv` + `Data.py` | 1,833 | 43 | 643 | 0.43 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 5,983 | 77 | 1,705 | 23.65 |
| visualizations | 494 | 5 | 221 | `Plots.py` | 2,716 | 43 | 1,062 | 5.50 |
| **total** | **6,755** | **89** | **1,578** | | **15,994** | **248** | **4,961** | **2.37** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,016 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Brannmark_loss_config` | 9 |
| the 18 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Brannmark_fit` | 16 |
| the 8 replicates | `Experiment.py`: `_build_experiment` | 16 |
| which data belong to a replicate | `Data.py`: `load_Brannmark_data` | 5 |
| the output grid of a condition | `Solver_settings.py`: `solver_settings_Brannmark` | 9 |

Together 55 code lines, plus the reaction module (31 code lines) and one small data file (31 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.2x smaller in bytes than PEtab's (7,412 against 16,051; 1.2x after gzip). PEtab's SBML is 4.1x the module. The conditions table has the same eight rows as PEtab's, and the two steps of the SBML's insulin rule are events.
* **Estimation problem:** 2.37x the bytes of PEtab's tables (15,994 against 6,755). The measurement table is 4,236 bytes against 1,833 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 23,406 bytes against 22,806 (1.0x).
