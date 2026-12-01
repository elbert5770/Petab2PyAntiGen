# How much does PyAntiGen compress Alkan_SciSignal2018?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 96 reactions among 36 species in one compartment, 4 initial assignments and 52 parameters; its conditions table gives, for each of 73 conditions, the levels of doxorubicin, gemcitabine and SN-38 (4 columns with the id). The twelve observables (sums of species; ten are scaled by a fitted parameter, two of them with an offset of 1) and their noise formulas are in `observables.tsv`, which part B counts on PEtab's side; PyAntiGen's module has the reactions and the 12 observables as rules of the model (the noise is a declared number in `Loss_config`). The S-phase and G2-phase signalling networks are the same 30 reactions (S has one more, the activation of ATR by single-strand breaks; the normalisation of the damage differs), so the module writes them once as a loop. The conditions table is the same 73 rows.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 103,769 | 2,832 | 2,832 | 5,862 |
| PEtab `conditions.tsv` | 2,140 | 74 | 74 | 430 |
| **PEtab, what is simulated: SBML + conditions** | **105,909 | 2,906 | 2,906 | 6,292** |
| Antimony from Tellurium (`sbmlToAntimony`) | 15,908 | 329 | 329 | 3,841 |
| ... without the `X is "name"` lines, annotations and notes | 13,345 | 220 | 220 | 3,001 |
| Antimony PyAntiGen generates (96 reactions, 12 rules, parameter and initial values) | 23,047 | 245 | 245 | 3,513 |
| PyAntiGen module: the reactions and rules (`dna_damage_response_Alkan_SciSignal2018.py`) | 12,871 | 146 | 121 | 2,690 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 3,817 | 102 | 102 | 1,307 |
| + conditions table (`data/*_conditions.csv`, 73 rows) | 2,138 | 74 | 74 | 427 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,372 | 18 | 12 | 450 |
| + `Experiment._build_experiment` (the 73 conditions) | 794 | 15 | 15 | 362 |
| **PyAntiGen, what is simulated: all of the above** | **20,992 | 355 | 324 | 5,236** |

In bytes PyAntiGen's definition is 5.0x smaller than PEtab's (20,992 against 105,909); after gzip 1.2x smaller (5,236 against 6,292). Against the Antimony Tellurium writes from the SBML (13,345 bytes clean) the whole PyAntiGen definition is 1.6x as large (324 against 220 code lines); the Antimony it generates is 1.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (44 estimated on log10 scales: 34 rate constants and probabilities, 10 scales of the readouts; 27 fixed, among them the twelve noise values; bounds, nominal values; 71 rows) | 4,606 | 72 | 1,330 | `Optimizer_settings.py` (nominal values are in the parameters file) | 4,803 | 90 | 1,222 | 1.04 |
| observables and noise model (12 observables and their noise formulas; the formulas are rules of the model, counted in A, the noise values are in `Loss_config`) | 1,451 | 13 | 385 | `Loss_config.py` (the observables of a condition and their declared sigmas) | 1,760 | 37 | 663 | 1.21 |
| measurements | 135,846 | 1,734 | 18,950 | `data/*.csv` + `Data.py` | 39,104 | 440 | 14,052 | 0.29 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,082 | 65 | 1,360 | 16.13 |
| visualizations | 8,121 | 64 | 768 | `Plots.py` | 1,979 | 34 | 827 | 0.24 |
| **total** | **150,277** | **1,896** | **21,575** | | **51,728** | **666** | **18,124** | **0.34** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,382 bytes, 139 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition, each with its declared sigma | `Loss_config.py`: `Alkan_loss_config` | 10 |
| the 44 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Alkan_fit` | 16 |
| the 73 conditions | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Alkan_data` | 3 |
| each condition's output times (an explicit list, its measurement times) | `Solver_settings.py`: `solver_settings_Alkan` | 5 |

Together 49 code lines, plus the reaction module (121 code lines) and one small data file (431 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 5.0x smaller in bytes than PEtab's (20,992 against 105,909; 1.2x smaller after gzip). PEtab's SBML is 8.1x the module. The conditions table has the same 73 rows as PEtab's.
* **Estimation problem:** 0.34x the bytes of PEtab's tables (51,728 against 150,277). The measurement table is 135,846 bytes against 39,104 for the data file and its loader (PEtab repeats the observable id, the condition id and the observable and noise parameters on every row; here a replicate and time is a row and an observable a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 72,720 bytes against 256,186 (3.5x).
