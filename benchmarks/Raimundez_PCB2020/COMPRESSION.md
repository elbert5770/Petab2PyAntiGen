# How much does PyAntiGen compress Raimundez_PCB2020?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 67 reactions, 22 species and 46 rules; PyAntiGen's module has 57 reactions (ten need the MET inhibitor, which is off in every condition) written as loops over the three phosphorylated dimer families and the six activators of RAS and PI3K, the 18 cell-line and medium rules, and the 79 observables as one loop over datasets. The 174 conditions of PEtab (eight columns) are 170 rows of five columns here: the inputs are events after a pre-equilibration, and the cell line and medium are flags the rules read.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 76,479 | 2,029 | 2,029 | 5,189 |
| PEtab `conditions.tsv` | 5,559 | 175 | 175 | 709 |
| **PEtab, what is simulated: SBML + conditions** | **82,038 | 2,204 | 2,204 | 5,898** |
| Antimony from Tellurium (`sbmlToAntimony`) | 14,976 | 321 | 321 | 3,752 |
| ... without the `X is "name"` lines, annotations and notes | 12,924 | 237 | 237 | 3,118 |
| Antimony PyAntiGen generates (57 reactions, rules, parameter and initial values) | 21,150 | 352 | 352 | 4,056 |
| PyAntiGen module: the reactions and rules (`egfr_met_erk_akt_Raimundez_PCB2020.py`) | 11,326 | 136 | 101 | 2,023 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 6,545 | 174 | 174 | 2,218 |
| + conditions table (`data/*_conditions.csv`, 170 rows) | 4,377 | 171 | 171 | 638 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,481 | 18 | 10 | 396 |
| + `Experiment._build_experiment` (the loop over conditions) | 849 | 16 | 16 | 403 |
| **PyAntiGen, what is simulated: all of the above** | **24,578 | 515 | 472 | 5,678** |

In bytes PyAntiGen's definition is 3.3x smaller than PEtab's (24,578 against 82,038); after gzip 1.0x (5,678 against 5,898). Against the Antimony Tellurium writes from the SBML (12,924 bytes clean) the whole PyAntiGen definition is 1.9x as large (472 against 237 code lines); the Antimony it generates is 1.6x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (136 estimated, 79 of them observable scales; bounds, scale, nominal values, 39 priors; 149 rows) | 13,241 | 150 | 2,746 | `Optimizer_settings.py` (nominal values are in the parameters file) | 6,700 | 93 | 1,729 | 0.51 |
| observables and noise model (79 observables, a declared sigma on each measurement; the formulas are rules of the model, counted in A) | 14,805 | 80 | 1,254 | `Loss_config.py` (the noise column of each observable) | 1,321 | 20 | 445 | 0.09 |
| measurements | 85,253 | 628 | 10,616 | `data/*.csv` + `Data.py` | 45,519 | 644 | 8,979 | 0.53 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + two stubs | 6,131 | 78 | 1,758 | 24.23 |
| visualizations | 28,873 | 180 | 1,787 | `Plots.py` | 1,869 | 32 | 805 | 0.06 |
| **total** | **142,425** | **1,051** | **16,545** | | **61,540** | **867** | **13,716** | **0.43** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,008 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their per-point sigma | `Loss_config.py`: `Raimundez_loss_config` | 9 |
| the 134 fitted parameters, their bounds, start, scale and priors (in constants above the function) | `Optimizer_settings.py`: `_build_Raimundez_fit` | 16 |
| what distinguishes the 170 conditions | `Update_parameters.py`: `update_Raimundez`; `Events.py`: `Raimundez_events` | 5 |
| one replicate per condition | `Experiment.py`: `_build_experiment` | 16 |
| which data belong to a replicate | `Data.py`: `load_Raimundez_data` | 9 |
| the pre-equilibration, the simulated minutes and the output grid | `Solver_settings.py`: `solver_settings_Raimundez` | 11 |

Together 66 code lines, plus the reaction module (101 code lines) and two small data files (171 + 628 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 3.3x smaller in bytes than PEtab's (24,578 against 82,038; 1.0x after gzip). PEtab's SBML is 6.8x the module. The conditions table is smaller too: five columns for 170 rows against eight columns for 174.
* **Estimation problem:** 0.43x the bytes of PEtab's tables (61,540 against 142,425). The measurement table is 85,253 bytes against 45,519 for the data file and its loader (PEtab repeats the observable id, both condition ids, the scale name and the sigma on every row; here an observable is a column and its sigma another). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver and pre-equilibration blocks).
* **Everything, harness excluded:** 86,118 bytes against 224,463 (2.6x).
