# How much does PyAntiGen compress Lang_PLOSComputBiol2024?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML is a rule-based model written out: 669 mass-action reactions among 124 species (each protein in every phosphorylation and binding state, in the cytoplasm and in the nucleus), 98 helper parameters (`_InitialConcN`) and 8 rules; PyAntiGen's module states what repeats once: 74 species, the 234 reactions of one compartment that run in both, the nucleus-only promoter chemistry, and the pore as a loop over the 50 shuttling species. The condition is one row.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 676,244 | 13,984 | 13,984 | 21,574 |
| PEtab `conditions.tsv` | 9,995 | 2 | 2 | 1,179 |
| **PEtab, what is simulated: SBML + conditions** | **686,239 | 13,986 | 13,986 | 22,753** |
| Antimony from Tellurium (`sbmlToAntimony`) | 192,459 | 1,431 | 1,431 | 18,618 |
| ... without the `X is "name"` lines, annotations and notes | 192,157 | 1,425 | 1,425 | 18,403 |
| Antimony PyAntiGen generates (663 reactions, 32 rules, parameter and initial values) | 118,618 | 1,320 | 1,320 | 14,977 |
| PyAntiGen module: the reactions and rules (`cell_cycle_Lang_PLOSComputBiol2024.py`) | 26,369 | 455 | 424 | 4,501 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 22,685 | 500 | 500 | 4,749 |
| + conditions table (`data/*_conditions.csv`, 1 row) | 13 | 2 | 2 | 33 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,159 | 16 | 10 | 373 |
| + `Experiment._build_experiment` (the one replicate) | 734 | 15 | 15 | 355 |
| **PyAntiGen, what is simulated: all of the above** | **50,960 | 988 | 951 | 10,011** |

In bytes PyAntiGen's definition is 13.5x smaller than PEtab's (50,960 against 686,239); after gzip 2.3x (10,011 against 22,753). Against the Antimony Tellurium writes from the SBML (192,157 bytes clean) the whole PyAntiGen definition is 3.8x smaller (951 against 1425 code lines); the Antimony it generates is 0.6x as large as the clean one (it has none of the SBML's helper parameters, unit definitions, annotations or the `compartment_ *` in front of every rate; it does multiply by the volumes the engine divides out).

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (294 estimated: 164 rate constants, 97 initial amounts, 16 offsets and scales, 17 of the noise; bounds, scale, nominal values, priors; 374 rows) | 25,262 | 376 | 6,453 | `Optimizer_settings.py` (nominal values are in the parameters file) | 22,783 | 352 | 5,511 | 0.90 |
| observables and noise model (16 observables; their noise is a rule of the model, counted in A) | 7,928 | 17 | 773 | `Loss_config.py` (the observables and their sigma rule) | 757 | 11 | 225 | 0.10 |
| measurements | 551,844 | 9,601 | 82,297 | `data/*.csv` + `Data.py` | 124,070 | 611 | 44,712 | 0.22 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,966 | 65 | 1,425 | 15.68 |
| visualizations | 2,651 | 17 | 465 | `Plots.py` | 1,233 | 21 | 580 | 0.47 |
| **total** | **587,938** | **10,024** | **90,130** | | **152,809** | **1,060** | **52,453** | **0.26** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,952 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the 16 observables and their sigma | `Loss_config.py`: `Lang_loss_config` | 8 |
| the 294 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Lang_fit` | 16 |
| the one replicate | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Lang_data` | 4 |
| the 600 output times | `Solver_settings.py`: `solver_settings_Lang` | 5 |

Together 48 code lines, plus the reaction module (424 code lines) and one small data file (601 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 13.5x smaller in bytes than PEtab's (50,960 against 686,239; 2.3x after gzip). PEtab's SBML is 25.6x the module. The condition is one row here as in PEtab; its 124 initial amounts are the parameters `ic_wt_*`.
* **Estimation problem:** 0.26x the bytes of PEtab's tables (152,809 against 587,938). The measurement table is 551,844 bytes against 124,070 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 203,769 bytes against 1,274,177 (6.3x).
