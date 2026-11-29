# How much does PyAntiGen compress Laske_PLOSComputBiol2019?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 52 reactions among 34 species, rules over 27 COPASI aliases (`ModelValue_N`) and the constants they read; PyAntiGen's module has the same 52 reactions as loops (the two binding sites, the two template RNAs, the eight segments, the proteins), the rules of the derived constants read directly, and the 26 observable and noise rules. The three conditions are a table of 3 rows.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 129,667 | 3,267 | 3,267 | 8,933 |
| PEtab `conditions.tsv` | 189 | 4 | 4 | 153 |
| **PEtab, what is simulated: SBML + conditions** | **129,856 | 3,271 | 3,271 | 9,086** |
| Antimony from Tellurium (`sbmlToAntimony`) | 27,144 | 573 | 573 | 6,359 |
| ... without the `X is "name"` lines, annotations and notes | 20,594 | 433 | 433 | 4,591 |
| Antimony PyAntiGen generates (52 reactions, 52 rules, parameter and initial values) | 10,297 | 222 | 222 | 2,272 |
| PyAntiGen module: the reactions and rules (`influenza_replication_Laske_PLOSComputBiol2019.py`) | 9,693 | 108 | 75 | 2,037 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 1,652 | 85 | 85 | 744 |
| + conditions table (`data/*_conditions.csv`, 3 rows) | 97 | 4 | 4 | 77 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,087 | 14 | 7 | 242 |
| + `Experiment._build_experiment` (the one replicate) | 734 | 15 | 15 | 349 |
| **PyAntiGen, what is simulated: all of the above** | **13,263 | 226 | 186 | 3,449** |

In bytes PyAntiGen's definition is 9.8x smaller than PEtab's (13,263 against 129,856); after gzip 2.6x (3,449 against 9,086). Against the Antimony Tellurium writes from the SBML (20,594 bytes clean) the whole PyAntiGen definition is 1.6x smaller (186 against 433 code lines); the Antimony it generates is 0.5x as large as the clean one (it has none of the SBML's 27 COPASI aliases, its unit definitions and annotations, or the `compartment_ *` in front of every rate).

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (13 estimated: 8 of the model and observables, 5 of the noise; bounds, scale, nominal values; 13 rows) | 786 | 14 | 328 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,448 | 57 | 1,008 | 4.39 |
| observables and noise model (13 observables; their noise is a rule of the model, counted in A) | 1,364 | 14 | 376 | `Loss_config.py` (the observables of a condition and their sigma rule) | 1,449 | 21 | 464 | 1.06 |
| measurements | 3,207 | 43 | 747 | `data/*.csv` + `Data.py` | 2,150 | 33 | 786 | 0.67 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,435 | 69 | 1,602 | 17.53 |
| visualizations | 657 | 6 | 302 | `Plots.py` | 2,086 | 37 | 813 | 3.18 |
| **total** | **6,267** | **90** | **1,895** | | **13,568** | **217** | **4,673** | **2.16** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,971 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Laske_loss_config` | 9 |
| the 13 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Laske_fit` | 16 |
| the one replicate | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Laske_data` | 4 |
| the simulated hours and the output grid | `Solver_settings.py`: `solver_settings_Laske` | 6 |

Together 50 code lines, plus the reaction module (75 code lines) and one small data file (23 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 9.8x smaller in bytes than PEtab's (13,263 against 129,856; 2.6x after gzip). PEtab's SBML is 13.4x the module. The conditions are a table of three rows here as in PEtab (the virions outside the cell and the protein synthesis rate).
* **Estimation problem:** 2.16x the bytes of PEtab's tables (13,568 against 6,267). The measurement table is 3,207 bytes against 2,150 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter, the observable parameters and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 26,831 bytes against 136,123 (5.1x).
