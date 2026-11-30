# How much does PyAntiGen compress Borghans_BiophysChem1997?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 8 reactions among 3 species in 3 compartments, each rate law written out in MathML, and 3 initial assignments. There is nothing to loop over: the module states the eight reactions one by one, so it can only be smaller by dropping the SBML's verbosity. The one condition has no column and needs no table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 13,671 | 367 | 367 | 1,998 |
| PEtab `conditions.tsv` | 40 | 2 | 2 | 53 |
| **PEtab, what is simulated: SBML + conditions** | **13,711 | 369 | 369 | 2,051** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,639 | 74 | 74 | 1,161 |
| ... without the `X is "name"` lines, annotations and notes | 1,900 | 50 | 50 | 828 |
| Antimony PyAntiGen generates (8 reactions, 1 rule, parameter and initial values) | 2,263 | 41 | 41 | 788 |
| PyAntiGen module: the reactions and rules (`ip3_calcium_oscillator_Borghans_BiophysChem1997.py`) | 3,070 | 41 | 21 | 574 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 904 | 29 | 29 | 547 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,013 | 13 | 7 | 314 |
| + `Experiment._build_experiment` (the one replicate) | 647 | 14 | 14 | 315 |
| **PyAntiGen, what is simulated: all of the above** | **5,634 | 97 | 71 | 1,770** |

In bytes PyAntiGen's definition is 2.4x smaller than PEtab's (5,634 against 13,711); after gzip 1.2x (1,770 against 2,051). Against the Antimony Tellurium writes from the SBML (1,900 bytes clean) the whole PyAntiGen definition is 3.0x as large (71 against 50 code lines); the Antimony it generates is 1.2x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (22 estimated and the noise parameter sigma: 19 on log10 scales, three initial amounts on a linear one; bounds, nominal values; 23 rows) | 1,214 | 24 | 507 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,707 | 65 | 1,008 | 3.05 |
| observables and noise model (one log10 observable with an offset and a scale, one estimated sigma; the formula is a rule of the model, counted in A) | 198 | 2 | 133 | `Loss_config.py` (the observables; their sigmas are in the data file) | 706 | 10 | 241 | 3.57 |
| measurements | 7,406 | 112 | 1,943 | `data/*.csv` + `Data.py` | 3,960 | 116 | 1,737 | 0.53 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,855 | 59 | 1,235 | 15.24 |
| visualizations | 225 | 2 | 186 | `Plots.py` | 999 | 20 | 467 | 4.44 |
| **total** | **9,296** | **153** | **2,911** | | **13,227** | **270** | **4,688** | **1.42** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,095 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observable (its one sigma is profiled by the engine) | `Loss_config.py`: `Borghans_loss_config` | 7 |
| the 22 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Borghans_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Borghans_data` | 2 |
| the simulated time and the output times (explicit: the 111 times are irregular) | `Solver_settings.py`: `solver_settings_Borghans` | 5 |

Together 43 code lines, plus the reaction module (21 code lines) and one small data file (112 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.4x smaller in bytes than PEtab's (5,634 against 13,711; 1.2x after gzip). PEtab's SBML is 4.5x the module. The one condition has no column, so it needs no table here.
* **Estimation problem:** 1.42x the bytes of PEtab's tables (13,227 against 9,296). The measurement table is 7,406 bytes against 3,960 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 18,861 bytes against 23,007 (1.2x).
