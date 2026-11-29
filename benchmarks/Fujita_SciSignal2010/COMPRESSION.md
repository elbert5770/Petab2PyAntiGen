# How much does PyAntiGen compress Fujita_SciSignal2010?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 11 reactions among 9 species, a rule for EGF (`piecewise(EGF_rate * time + EGF_0, time <= EGF_end, 0)`) and 20 parameters; its conditions table has 16 conditions (six steps, six pulses, four ramps) of which the six steps have measurements. PyAntiGen's module is the 11 reactions and the three observables; EGF is a parameter that each of the six steps sets, so the rule and its two other parameters are not in the model.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 13,395 | 334 | 334 | 1,801 |
| PEtab `conditions.tsv` | 938 | 17 | 17 | 237 |
| **PEtab, what is simulated: SBML + conditions** | **14,333 | 351 | 351 | 2,038** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,946 | 76 | 76 | 1,036 |
| ... without the `X is "name"` lines, annotations and notes | 2,408 | 61 | 61 | 875 |
| Antimony PyAntiGen generates (11 reactions, 3 rules, parameter and initial values) | 2,615 | 55 | 55 | 781 |
| PyAntiGen module: the reactions and rules (`egf_akt_s6_Fujita_SciSignal2010.py`) | 3,480 | 44 | 29 | 679 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 951 | 33 | 33 | 518 |
| + conditions table (`data/*_conditions.csv`, 6 rows) | 152 | 7 | 7 | 82 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,179 | 14 | 7 | 303 |
| + `Experiment._build_experiment` (the 6 replicates) | 741 | 15 | 15 | 345 |
| **PyAntiGen, what is simulated: all of the above** | **6,503 | 113 | 91 | 1,927** |

In bytes PyAntiGen's definition is 2.2x smaller than PEtab's (6,503 against 14,333); after gzip 1.1x (1,927 against 2,038). Against the Antimony Tellurium writes from the SBML (2,408 bytes clean) the whole PyAntiGen definition is 2.7x as large (91 against 61 code lines); the Antimony it generates is 1.1x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (19 estimated on log10 scales: rate constants, initial amounts, the three scales; bounds, nominal values; 19 rows) | 1,564 | 20 | 531 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,815 | 65 | 1,011 | 2.44 |
| observables and noise model (3 observables, a sigma declared on every measurement; the formulas are rules of the model, counted in A) | 377 | 4 | 175 | `Loss_config.py` (the observables and their sigma rule) | 707 | 11 | 248 | 1.88 |
| measurements | 14,537 | 145 | 2,050 | `data/*.csv` + `Data.py` | 4,676 | 58 | 1,605 | 0.32 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,563 | 56 | 1,174 | 14.08 |
| visualizations | 2,416 | 19 | 337 | `Plots.py` | 1,335 | 21 | 607 | 0.55 |
| **total** | **19,147** | **201** | **3,235** | | **14,096** | **211** | **4,645** | **0.74** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,188 bytes, 139 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Fujita_loss_config` | 8 |
| the 19 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Fujita_fit` | 16 |
| the 6 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Fujita_data` | 3 |
| the output grid of a condition | `Solver_settings.py`: `solver_settings_Fujita` | 2 |

Together 44 code lines, plus the reaction module (29 code lines) and one small data file (49 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.2x smaller in bytes than PEtab's (6,503 against 14,333; 1.1x after gzip). PEtab's SBML is 3.8x the module. The conditions table is the six steps that have data, with their EGF concentration, against sixteen conditions with three values each in PEtab.
* **Estimation problem:** 0.74x the bytes of PEtab's tables (14,096 against 19,147). The measurement table is 14,537 bytes against 4,676 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 20,599 bytes against 33,480 (1.6x).
