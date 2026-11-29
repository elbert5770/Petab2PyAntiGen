# How much does PyAntiGen compress Giordano_Nature2020?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 13 reactions, 13 species (three of them sums of the others, for the observables) and 17 rules; fourteen rate constants are each a sum of `piecewise` terms of time. PyAntiGen's module has the thirteen reactions, the fourteen rate constants as one table of (value, last day) and one loop, and the seven observables. PEtab's five conditions differ only in values that act from day 50 on, after the data: they are not in the model.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 164,027 | 3,796 | 3,796 | 7,991 |
| PEtab `conditions.tsv` | 632 | 6 | 6 | 213 |
| **PEtab, what is simulated: SBML + conditions** | **164,659 | 3,802 | 3,802 | 8,204** |
| Antimony from Tellurium (`sbmlToAntimony`) | 17,650 | 318 | 318 | 3,765 |
| ... without the `X is "name"` lines, annotations and notes | 13,841 | 260 | 260 | 2,312 |
| Antimony PyAntiGen generates (13 reactions, 21 rules, parameter and initial values) | 4,456 | 104 | 104 | 1,074 |
| PyAntiGen module: the reactions and rules (`sidarthe_Giordano_Nature2020.py`) | 5,959 | 82 | 61 | 1,144 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 1,117 | 61 | 61 | 507 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 807 | 12 | 6 | 219 |
| + `Experiment._build_experiment` (the one replicate) | 650 | 14 | 14 | 312 |
| **PyAntiGen, what is simulated: all of the above** | **8,533 | 169 | 142 | 2,202** |

In bytes PyAntiGen's definition is 19.3x smaller than PEtab's (8,533 against 164,659); after gzip 3.7x (2,202 against 8,204). Against the Antimony Tellurium writes from the SBML (13,841 bytes clean) the whole PyAntiGen definition is 1.6x smaller (142 against 260 code lines); the Antimony it generates is 0.3x as large as the clean one (the SBML writes the fourteen piecewise rate constants out as sums of `piecewise` terms, with unit definitions and annotations; the generator writes each as one `piecewise` and has none of those).

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (50 estimated: 43 rate constants, 7 noise; bounds, scale, nominal values; 50 rows) | 2,157 | 51 | 527 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,888 | 85 | 1,022 | 1.80 |
| observables and noise model (seven observables, one estimated sigma each; the formulas are rules of the model, counted in A) | 709 | 8 | 246 | `Loss_config.py` (the observables; their sigmas are profiled) | 680 | 10 | 229 | 0.96 |
| measurements | 18,593 | 314 | 2,563 | `data/*.csv` + `Data.py` | 4,423 | 51 | 1,674 | 0.24 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,816 | 59 | 1,225 | 15.08 |
| visualizations | 1,007 | 8 | 284 | `Plots.py` | 1,494 | 24 | 665 | 1.48 |
| **total** | **22,719** | **394** | **3,762** | | **14,301** | **229** | **4,815** | **0.63** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,945 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Giordano_loss_config` | 7 |
| the 43 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Giordano_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Giordano_data` | 2 |
| the output times | `Solver_settings.py`: `solver_settings_Giordano` | 5 |

Together 43 code lines, plus the reaction module (61 code lines) and one small data file (47 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 19.3x smaller in bytes than PEtab's (8,533 against 164,659; 3.7x after gzip). PEtab's SBML is 27.5x the module. The five conditions differ only after the data, so the model has no conditions table.
* **Estimation problem:** 0.63x the bytes of PEtab's tables (14,301 against 22,719). The measurement table is 18,593 bytes against 4,423 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 22,834 bytes against 187,378 (8.2x).
