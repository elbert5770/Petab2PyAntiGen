# How much does PyAntiGen compress Isensee_JCB2018?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML is 43 reactions among 25 species, each with its own function-definition-style rate law, eight assignment rules for the medium's inputs (each a level times a `piecewise` of time) and 69 parameters; the conditions table gives every one of the 123 conditions a level and a time for 8 inputs. PyAntiGen's module is 35 reactions (eight of the SBML's never run: their rate constants are 0), the observables and their sigma as rules, a conditions table of the 7 inputs' levels and times, and an event per input a condition switches on.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 54,621 | 1,364 | 1,364 | 4,957 |
| PEtab `conditions.tsv` | 12,693 | 124 | 124 | 1,063 |
| **PEtab, what is simulated: SBML + conditions** | **67,314 | 1,488 | 1,488 | 6,020** |
| Antimony from Tellurium (`sbmlToAntimony`) | 11,544 | 273 | 273 | 3,081 |
| ... without the `X is "name"` lines, annotations and notes | 9,524 | 199 | 199 | 2,429 |
| Antimony PyAntiGen generates (35 reactions, 13 rules, parameter and initial values) | 10,074 | 151 | 151 | 2,077 |
| PyAntiGen module: the reactions and rules (`camp_pka_Isensee_JCB2018.py`) | 10,161 | 111 | 75 | 1,531 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 2,652 | 83 | 83 | 1,176 |
| + conditions table (`data/*_conditions.csv`, 123 rows) | 5,719 | 124 | 124 | 699 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 2,078 | 29 | 21 | 528 |
| + `Experiment._build_experiment` (the 123 replicates) | 807 | 16 | 16 | 386 |
| **PyAntiGen, what is simulated: all of the above** | **21,417 | 363 | 319 | 4,320** |

In bytes PyAntiGen's definition is 3.1x smaller than PEtab's (21,417 against 67,314); after gzip 1.4x (4,320 against 6,020). Against the Antimony Tellurium writes from the SBML (9,524 bytes clean) the whole PyAntiGen definition is 2.2x as large (319 against 199 code lines); the Antimony it generates is 1.1x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (46 estimated on log10 scales: kinetic constants, the dataset scales and the sigmas' parameters; bounds, nominal values, 20 priors; 51 rows) | 4,562 | 51 | 1,414 | `Optimizer_settings.py` (nominal values are in the parameters file) | 6,198 | 113 | 1,546 | 1.36 |
| observables and noise model (3 observables; the sigma of each is a rule of the model, counted in A) | 1,159 | 4 | 321 | `Loss_config.py` (the observables and their sigma rule) | 1,354 | 20 | 454 | 1.17 |
| measurements | 148,270 | 688 | 8,531 | `data/*.csv` + `Data.py` | 26,008 | 700 | 6,931 | 0.18 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 6,578 | 89 | 1,857 | 26.00 |
| visualizations | 6,917 | 36 | 750 | `Plots.py` | 1,764 | 30 | 786 | 0.26 |
| **total** | **161,161** | **792** | **11,158** | | **41,902** | **952** | **11,574** | **0.26** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,886 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Isensee_loss_config` | 9 |
| the 46 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Isensee_fit` | 16 |
| the 123 replicates | `Experiment.py`: `_build_experiment` | 16 |
| which data belong to a replicate | `Data.py`: `load_Isensee_data` | 5 |
| the pre-equilibration and the output grid of a condition | `Solver_settings.py`: `solver_settings_Isensee` | 11 |

Together 57 code lines, plus the reaction module (75 code lines) and one small data file (688 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 3.1x smaller in bytes than PEtab's (21,417 against 67,314; 1.4x after gzip). PEtab's SBML is 5.4x the module. The conditions table has 14 value columns here against 16 in PEtab (4-ABnOH, which nothing reads, is gone), and the inputs become events.
* **Estimation problem:** 0.26x the bytes of PEtab's tables (41,902 against 161,161). The measurement table is 148,270 bytes against 26,008 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 63,319 bytes against 228,475 (3.6x).
