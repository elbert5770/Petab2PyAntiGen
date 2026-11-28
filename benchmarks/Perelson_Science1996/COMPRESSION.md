# How much does PyAntiGen compress Perelson_Science1996?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 5 reactions and 4 species; PyAntiGen's module has the same five (the clearance of infectious and non-infectious virus is a loop of two) and the log10 rule of the observable. PEtab's one condition changes nothing, so there is no conditions table on this side.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 5,967 | 136 | 136 | 1,256 |
| PEtab `conditions.tsv` | 53 | 2 | 2 | 59 |
| **PEtab, what is simulated: SBML + conditions** | **6,020 | 138 | 138 | 1,315** |
| Antimony from Tellurium (`sbmlToAntimony`) | 984 | 35 | 35 | 538 |
| ... without the `X is "name"` lines, annotations and notes | 547 | 24 | 24 | 323 |
| Antimony PyAntiGen generates (5 reactions, 1 rule, parameter and initial values) | 890 | 21 | 21 | 360 |
| PyAntiGen module: the reactions and rules (`viral_dynamics_Perelson_Science1996.py`) | 2,393 | 30 | 16 | 462 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 327 | 12 | 12 | 265 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 727 | 11 | 6 | 221 |
| + `Experiment._build_experiment` (the one replicate) | 644 | 14 | 14 | 309 |
| **PyAntiGen, what is simulated: all of the above** | **4,091 | 67 | 48 | 1,277** |

In bytes PyAntiGen's definition is 1.5x smaller than PEtab's (4,091 against 6,020); after gzip 1.0x (1,277 against 1,315). Against the Antimony Tellurium writes from the SBML (547 bytes clean) the whole PyAntiGen definition is 7.5x as large (48 against 24 code lines); the Antimony it generates is 1.6x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (3 estimated, 3 fixed; bounds, scale, nominal values; 6 rows) | 406 | 7 | 219 | `Optimizer_settings.py` (nominal values are in the parameters file) | 2,721 | 41 | 849 | 6.70 |
| observables and noise model (one log10 observable, one estimated sigma; the formula is a rule of the model, counted in A) | 184 | 2 | 129 | `Loss_config.py` (the observable; its sigma is profiled) | 619 | 9 | 187 | 3.36 |
| measurements | 1,389 | 17 | 275 | `data/*.csv` + `Data.py` | 662 | 21 | 373 | 0.48 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,709 | 63 | 1,258 | 14.66 |
| visualizations | 247 | 2 | 181 | `Plots.py` | 992 | 19 | 486 | 4.02 |
| **total** | **2,479** | **41** | **946** | | **8,703** | **153** | **3,153** | **3.51** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,929 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observable and its sigma | `Loss_config.py`: `Perelson_loss_config` | 7 |
| the 2 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Perelson_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Perelson_data` | 2 |
| the simulated days and the output grid | `Solver_settings.py`: `solver_settings_Perelson` | 4 |

Together 42 code lines, plus the reaction module (16 code lines) and one small data file (17 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.5x smaller in bytes than PEtab's (4,091 against 6,020; 1.0x after gzip). PEtab's SBML is 2.5x the module. The one condition that changes nothing needs no table here.
* **Estimation problem:** 3.51x the bytes of PEtab's tables (8,703 against 2,479). The measurement table is 1,389 bytes against 662 for the data file and its loader (PEtab repeats the observable id, both condition ids and the noise parameter on every row; here the observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 12,794 bytes against 8,499 (0.7x).
