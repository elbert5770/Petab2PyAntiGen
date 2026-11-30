# How much does PyAntiGen compress Blasi_CellSystems2016?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 32 reactions among 16 states of histone H4, each rate law written out in MathML, 34 parameters of which 25 are assignment rules `a_k5 := a_basal`. The states are the subsets of four lysines and the reactions add one lysine to a state, so the module generates them from the names (`edges()`) and keeps only the seven rates that differ from the basal one. The one condition has no column and needs no table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 38,868 | 1,055 | 1,055 | 2,891 |
| PEtab `conditions.tsv` | 35 | 2 | 2 | 47 |
| **PEtab, what is simulated: SBML + conditions** | **38,903 | 1,057 | 1,057 | 2,938** |
| Antimony from Tellurium (`sbmlToAntimony`) | 6,850 | 209 | 209 | 1,646 |
| ... without the `X is "name"` lines, annotations and notes | 5,286 | 148 | 148 | 1,187 |
| Antimony PyAntiGen generates (32 reactions, 15 rules, parameter and initial values) | 6,866 | 90 | 90 | 921 |
| PyAntiGen module: the reactions and rules (`h4_acetylation_Blasi_CellSystems2016.py`) | 3,908 | 58 | 44 | 855 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 756 | 28 | 28 | 373 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 658 | 11 | 6 | 219 |
| + `Experiment._build_experiment` (the one replicate) | 638 | 14 | 14 | 308 |
| **PyAntiGen, what is simulated: all of the above** | **5,960 | 111 | 92 | 1,775** |

In bytes PyAntiGen's definition is 6.5x smaller than PEtab's (5,960 against 38,903); after gzip 1.7x (1,775 against 2,938). Against the Antimony Tellurium writes from the SBML (5,286 bytes clean) the whole PyAntiGen definition is 1.1x as large (92 against 148 code lines); the Antimony it generates is 1.3x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (eight estimated acetylation rates on log10 scales and the noise parameter sigma, d fixed; bounds, nominal values; 10 rows) | 633 | 11 | 267 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,144 | 50 | 917 | 4.97 |
| observables and noise model (16 log observables, one estimated sigma for all; the formulas are rules of the model, counted in A) | 1,210 | 17 | 241 | `Loss_config.py` (the observables; their sigmas are in the data file) | 749 | 11 | 248 | 0.62 |
| measurements | 12,617 | 253 | 1,826 | `data/*.csv` + `Data.py` | 5,730 | 23 | 2,665 | 0.45 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,829 | 54 | 1,091 | 15.13 |
| visualizations | 2,017 | 16 | 295 | `Plots.py` | 1,403 | 25 | 657 | 0.70 |
| **total** | **16,730** | **310** | **2,771** | | **14,855** | **163** | **5,578** | **0.89** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,027 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables (their one shared sigma is profiled by the engine) | `Loss_config.py`: `Blasi_loss_config` | 8 |
| the 8 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Blasi_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Blasi_data` | 2 |
| the time the steady state is read at | `Solver_settings.py`: `solver_settings_Blasi` | 2 |

Together 41 code lines, plus the reaction module (44 code lines) and one small data file (19 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 6.5x smaller in bytes than PEtab's (5,960 against 38,903; 1.7x after gzip). PEtab's SBML is 9.9x the module. The one condition has no column, so it needs no table here.
* **Estimation problem:** 0.89x the bytes of PEtab's tables (14,855 against 16,730). The measurement table is 12,617 bytes against 5,730 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 20,815 bytes against 55,633 (2.7x).
