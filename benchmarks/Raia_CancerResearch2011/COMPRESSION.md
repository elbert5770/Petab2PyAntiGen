# How much does PyAntiGen compress Raia_CancerResearch2011?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 16 reactions, 14 species and 19 parameters; PyAntiGen's module has the same 16 reactions (the SBML's own rate laws, written with the compartment volumes) and 16 rules: the eight observables and, for each, the sigma `sd_abs + sd_rel * y` that PEtab states in the observables table. The 4 conditions of PEtab (three columns) are 4 rows of two columns here: the dose is a parameter each replicate sets.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 17,866 | 441 | 441 | 2,301 |
| PEtab `conditions.tsv` | 161 | 5 | 5 | 105 |
| **PEtab, what is simulated: SBML + conditions** | **18,027 | 446 | 446 | 2,406** |
| Antimony from Tellurium (`sbmlToAntimony`) | 3,880 | 101 | 101 | 1,429 |
| ... without the `X is "name"` lines, annotations and notes | 3,086 | 72 | 72 | 1,091 |
| Antimony PyAntiGen generates (16 reactions, 16 rules, parameter and initial values) | 5,521 | 106 | 106 | 1,463 |
| PyAntiGen module: the reactions and rules (`il13_jak2_stat5_Raia_CancerResearch2011.py`) | 6,920 | 79 | 51 | 1,263 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 1,831 | 60 | 60 | 913 |
| + conditions table (`data/*_conditions.csv`, 4 rows) | 83 | 5 | 5 | 71 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,079 | 13 | 7 | 269 |
| + `Experiment._build_experiment` (the loop over conditions) | 728 | 15 | 15 | 350 |
| **PyAntiGen, what is simulated: all of the above** | **10,641 | 172 | 138 | 2,866** |

In bytes PyAntiGen's definition is 1.7x smaller than PEtab's (10,641 against 18,027); after gzip 0.8x (2,866 against 2,406). Against the Antimony Tellurium writes from the SBML (3,086 bytes clean) the whole PyAntiGen definition is 3.4x as large (138 against 72 code lines); the Antimony it generates is 1.8x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (39 estimated: 18 rate constants, 5 scales, 16 noise parameters; bounds, scale, nominal values; 39 rows) | 2,645 | 40 | 808 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,667 | 48 | 1,138 | 1.39 |
| observables and noise model (8 observables, noise sd_abs + sd_rel * y; the formulas and the sigmas are rules of the model, counted in A) | 1,676 | 9 | 339 | `Loss_config.py` (the observables and their sigma column) | 1,327 | 21 | 461 | 0.79 |
| measurements | 24,659 | 206 | 2,549 | `data/*.csv` + `Data.py` | 4,741 | 80 | 1,985 | 0.19 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,264 | 71 | 1,499 | 16.85 |
| visualizations | 2,827 | 24 | 391 | `Plots.py` | 1,662 | 30 | 770 | 0.59 |
| **total** | **32,060** | **292** | **4,229** | | **15,661** | **250** | **5,853** | **0.49** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,965 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and the column that is each one's sigma | `Loss_config.py`: `Raia_loss_config` | 9 |
| the 39 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Raia_fit` | 16 |
| what distinguishes the 4 conditions | `Update_parameters.py`: `update_Raia` | 2 |
| one replicate per condition | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Raia_data` | 4 |
| the simulated minutes and the output grid | `Solver_settings.py`: `solver_settings_Raia` | 6 |

Together 52 code lines, plus the reaction module (51 code lines) and two small data files (5 + 70 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.7x smaller in bytes than PEtab's (10,641 against 18,027; 0.8x after gzip). PEtab's SBML is 2.6x the module. The conditions table is smaller too: two columns for 4 rows against three.
* **Estimation problem:** 0.49x the bytes of PEtab's tables (15,661 against 32,060). The measurement table is 24,659 bytes against 4,741 for the data file and its loader (PEtab repeats the observable id, both condition ids, the observable and noise parameters on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 26,302 bytes against 50,087 (1.9x).
