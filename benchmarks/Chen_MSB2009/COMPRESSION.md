# How much does PyAntiGen compress Chen_MSB2009?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 827 reversible mass-action reactions among 500 species, each written out with its own rate law (forward and backward constant, the product as a modifier). PyAntiGen's module is one table, `kf | kr : reactants>product ...`, in which 107 pairs of rate constants cover all 827 reactions, plus the six smoothed steps (one function) and the observables. The four conditions set two values each, a four-row table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 1,000,788 | 29,087 | 29,087 | 31,043 |
| PEtab `conditions.tsv` | 122 | 5 | 5 | 95 |
| **PEtab, what is simulated: SBML + conditions** | **1,000,910 | 29,092 | 29,092 | 31,138** |
| Antimony from Tellurium (`sbmlToAntimony`) | 109,978 | 2,987 | 2,987 | 27,627 |
| ... without the `X is "name"` lines, annotations and notes | 71,062 | 1,650 | 1,650 | 18,079 |
| Antimony PyAntiGen generates (827 reactions, 9 rules, parameter and initial values) | 117,309 | 1,556 | 1,556 | 15,698 |
| PyAntiGen module: the reactions and rules (`erbb_network_Chen_MSB2009.py`) | 18,212 | 175 | 157 | 5,670 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 3,321 | 221 | 221 | 1,229 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 963 | 13 | 7 | 225 |
| + `Experiment._build_experiment` (the one replicate) | 756 | 15 | 15 | 371 |
| **PyAntiGen, what is simulated: all of the above** | **23,362 | 429 | 405 | 7,579** |

In bytes PyAntiGen's definition is 42.8x smaller than PEtab's (23,362 against 1,000,910); after gzip 4.1x (7,579 against 31,138). Against the Antimony Tellurium writes from the SBML (71,062 bytes clean) the whole PyAntiGen definition is 3.0x smaller (405 against 1650 code lines); the Antimony it generates is 1.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (155 estimated, all log10; 188 rows) | 6,984 | 189 | 1,641 | `Optimizer_settings.py` (nominal values are in the parameters file) | 4,010 | 53 | 1,109 | 0.57 |
| observables and noise model (three observables, a sigma in every measurement row; the formulas are rules of the model, counted in A) | 1,944 | 4 | 622 | `Loss_config.py` (the observables; their sigmas are in the data file) | 689 | 11 | 253 | 0.35 |
| measurements | 7,699 | 121 | 928 | `data/*.csv` + `Data.py` | 2,635 | 50 | 785 | 0.34 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,177 | 60 | 1,269 | 16.51 |
| visualizations | 1,617 | 13 | 304 | `Plots.py` | 1,305 | 22 | 611 | 0.81 |
| **total** | **18,497** | **340** | **3,637** | | **12,816** | **196** | **4,027** | **0.69** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,212 bytes, 139 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Chen_loss_config` | 8 |
| the 155 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Chen_fit` | 16 |
| the four replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Chen_data` | 3 |
| the simulated days and the output grid | `Solver_settings.py`: `solver_settings_Chen` | 5 |

Together 47 code lines, plus the reaction module (157 code lines) and one small data file (41 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 42.8x smaller in bytes than PEtab's (23,362 against 1,000,910; 4.1x after gzip). PEtab's SBML is 55.0x the module. The four conditions are a four-row table (counted in part A).
* **Estimation problem:** 0.69x the bytes of PEtab's tables (12,816 against 18,497). The measurement table is 7,699 bytes against 2,635 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 36,178 bytes against 1,019,407 (28.2x).
