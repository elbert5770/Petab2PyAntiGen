# How much does PyAntiGen compress Bruno_JExpBot2016?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 6 first-order reactions among 7 species, each with a rate constant and a multiplier, 5 initial assignments (`bcar = init_bcar`, ...) and 17 parameters; its conditions table sets, in each of six conditions, an initial amount and six multipliers (11 columns). PyAntiGen's module is the 6 reactions, written once each with their multiplier, and the five observables PEtab has data for (a sixth, `obio`, has none); the conditions table is the same six rows, in which a name stands for an estimated parameter.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 9,583 | 222 | 222 | 1,556 |
| PEtab `conditions.tsv` | 521 | 7 | 7 | 192 |
| **PEtab, what is simulated: SBML + conditions** | **10,104 | 229 | 229 | 1,748** |
| Antimony from Tellurium (`sbmlToAntimony`) | 2,503 | 73 | 73 | 924 |
| ... without the `X is "name"` lines, annotations and notes | 1,715 | 48 | 48 | 623 |
| Antimony PyAntiGen generates (6 reactions, 5 rules, parameter and initial values) | 2,155 | 51 | 51 | 630 |
| PyAntiGen module: the reactions and rules (`carotenoid_cleavage_Bruno_JExpBot2016.py`) | 2,647 | 36 | 20 | 499 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 1,235 | 34 | 34 | 475 |
| + conditions table (`data/*_conditions.csv`, 6 rows) | 439 | 7 | 7 | 169 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 2,221 | 32 | 24 | 553 |
| + `Experiment._build_experiment` (the 6 replicates) | 784 | 15 | 15 | 370 |
| **PyAntiGen, what is simulated: all of the above** | **7,326 | 124 | 100 | 2,066** |

In bytes PyAntiGen's definition is 1.4x smaller than PEtab's (7,326 against 10,104); after gzip 0.8x (2,066 against 1,748). Against the Antimony Tellurium writes from the SBML (1,715 bytes clean) the whole PyAntiGen definition is 4.3x as large (100 against 48 code lines); the Antimony it generates is 1.3x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (13 estimated on log10 scales: six initial amounts, five rate constants, the enzyme factor szea; bounds, nominal values; 13 rows) | 758 | 14 | 339 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,548 | 59 | 975 | 4.68 |
| observables and noise model (6 observables, five with a sigma declared on every measurement; the formulas are rules of the model, counted in A) | 357 | 7 | 161 | `Loss_config.py` (the observables and their sigma rule) | 1,240 | 20 | 426 | 3.47 |
| measurements | 4,706 | 78 | 1,016 | `data/*.csv` + `Data.py` | 3,321 | 52 | 1,139 | 0.71 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,707 | 56 | 1,202 | 14.65 |
| visualizations | 2,438 | 19 | 392 | `Plots.py` | 1,658 | 26 | 732 | 0.68 |
| **total** | **8,512** | **131** | **2,050** | | **13,474** | **213** | **4,474** | **1.58** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,192 bytes, 139 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Bruno_loss_config` | 8 |
| the 13 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Bruno_fit` | 16 |
| the 6 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Bruno_data` | 3 |
| the output grid of a condition | `Solver_settings.py`: `solver_settings_Bruno` | 2 |

Together 44 code lines, plus the reaction module (20 code lines) and one small data file (43 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.4x smaller in bytes than PEtab's (7,326 against 10,104; 0.8x after gzip). PEtab's SBML is 3.6x the module. The conditions table has the same six rows as PEtab's.
* **Estimation problem:** 1.58x the bytes of PEtab's tables (13,474 against 8,512). The measurement table is 4,706 bytes against 3,321 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 20,800 bytes against 18,616 (0.9x).
