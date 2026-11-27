# How much does PyAntiGen compress SalazarCavazos_MBoC2020?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML is the output of a rule-based model: 618 reactions among 75 anonymous species (`species_1` ... `species_75`), each reaction a kinetic law over species ids and its own MathML tree. PyAntiGen has the structure behind it: 18 modification states of one receptor (Y1068 unphosphorylated, phosphorylated or GRB2-bound; Y1173 unphosphorylated, phosphorylated or SHC1-bound; the other tyrosines unphosphorylated or phosphorylated) in four forms (free, ligand-bound, dimer donor, dimer receiver), and eight loops over them that write every one of PEtab's reactions (`tests/test_salazar.py` matches the two reaction graphs one to one).

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 492,880 | 12,379 | 12,379 | 11,380 |
| PEtab `conditions.tsv` | 72 | 5 | 5 | 74 |
| **PEtab, what is simulated: SBML + conditions** | **492,952 | 12,384 | 12,384 | 11,454** |
| Antimony from Tellurium (`sbmlToAntimony`) | 71,084 | 912 | 912 | 8,836 |
| ... without the `X is "name"` lines, annotations and notes | 70,955 | 910 | 910 | 8,725 |
| Antimony PyAntiGen generates (618 reactions, rules, parameter and initial values) | 107,143 | 802 | 802 | 8,794 |
| PyAntiGen module: the reactions and rules (`egfr_grb2_shc1_SalazarCavazos_MBoC2020.py`) | 7,004 | 97 | 66 | 1,048 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 2,437 | 103 | 103 | 674 |
| + conditions table (`data/*_conditions.csv`, 4 rows) | 70 | 5 | 5 | 74 |
| + hooks (`Update_parameters.py`, `Update_opt_parameters.py`) | 1,166 | 13 | 6 | 250 |
| + `Experiment._build_experiment` (the loop over conditions) | 724 | 15 | 15 | 341 |
| **PyAntiGen, what is simulated: all of the above** | **11,401 | 233 | 195 | 2,387** |

In bytes PyAntiGen's definition is 43.2x smaller than PEtab's (11,401 against 492,952); after gzip 4.8x (2,387 against 11,454). Against the Antimony Tellurium writes from the SBML (70,955 bytes clean) the whole PyAntiGen definition is 6.2x smaller (195 against 910 code lines); the Antimony it generates is 1.5x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (6 estimated; bounds, scale, nominal values; 6 rows) | 399 | 7 | 237 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,079 | 47 | 973 | 7.72 |
| observables and noise model (4 observables, a declared sigma on each measurement; the formulas are rules of the model, counted in A) | 550 | 5 | 196 | `Loss_config.py` (the noise column of each observable) | 1,370 | 21 | 481 | 2.49 |
| measurements | 1,358 | 19 | 338 | `data/*.csv` + `Data.py` | 1,148 | 17 | 518 | 0.85 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + two stubs | 4,090 | 65 | 1,434 | 16.17 |
| visualizations | 559 | 4 | 246 | `Plots.py` | 2,352 | 40 | 949 | 4.21 |
| **total** | **3,119** | **48** | **1,159** | | **12,039** | **190** | **4,355** | **3.86** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,262 bytes, 140 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their per-point sigma | `Loss_config.py`: `Salazar_loss_config` | 9 |
| the 6 fitted parameters, their bounds, start and scale | `Optimizer_settings.py`: `_build_Salazar_fit` | 16 |
| what distinguishes the 4 conditions | `Update_parameters.py`: `update_Salazar` | 2 |
| one replicate per condition | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Salazar_data` | 4 |
| the simulated seconds and the output grid | `Solver_settings.py`: `solver_settings_Salazar` | 8 |

Together 54 code lines, plus the reaction module (66 code lines) and two small data files (5 + 7 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 43.2x smaller in bytes than PEtab's (11,401 against 492,952; 4.8x after gzip). PEtab's SBML is 70.4x the reaction module: 618 kinetic laws as MathML trees over anonymous species ids, against eight loops over named modification states.
* **Estimation problem:** 3.86x the bytes of PEtab's tables (12,039 against 3,119). It is tiny here (6 parameters, 18 measurements, 4 conditions), so what PyAntiGen has and PEtab has no place for (the optimizer variants, the loss configuration, the solver grid, the plots) outweighs it; the measurement table is 1,358 bytes against 1,148 for the data file and its loader.
* **Everything, harness excluded:** 23,440 bytes against 496,071 (21.2x).
