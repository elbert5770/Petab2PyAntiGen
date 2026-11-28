# How much does PyAntiGen compress Rahman_MBS2016?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 16 reactions, 7 species and 5 rules; PyAntiGen's module has the same 16 reactions as four loops (worsening, improvement, treatment, death) and the rules of the force of infection and of the observable. PEtab's one condition changes nothing (a row of two columns, no parameter), so there is no conditions table on this side.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 18,182 | 435 | 435 | 1,816 |
| PEtab `conditions.tsv` | 50 | 2 | 2 | 49 |
| **PEtab, what is simulated: SBML + conditions** | **18,232 | 437 | 437 | 1,865** |
| Antimony from Tellurium (`sbmlToAntimony`) | 6,005 | 112 | 112 | 1,206 |
| ... without the `X is "name"` lines, annotations and notes | 5,892 | 110 | 110 | 1,136 |
| Antimony PyAntiGen generates (16 reactions, 5 rules, parameter and initial values) | 4,254 | 58 | 58 | 870 |
| PyAntiGen module: the reactions and rules (`infection_stages_Rahman_MBS2016.py`) | 4,467 | 55 | 36 | 832 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 1,191 | 31 | 31 | 525 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 709 | 11 | 6 | 221 |
| + `Experiment._build_experiment` (the one replicate) | 647 | 14 | 14 | 315 |
| **PyAntiGen, what is simulated: all of the above** | **7,014 | 111 | 87 | 1,913** |

In bytes PyAntiGen's definition is 2.6x smaller than PEtab's (7,014 against 18,232); after gzip 1.0x (1,913 against 1,865). Against the Antimony Tellurium writes from the SBML (5,892 bytes clean) the whole PyAntiGen definition is 1.2x as large (87 against 110 code lines); the Antimony it generates is 0.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (9 estimated, all log10; bounds, scale, nominal values; 9 rows) | 584 | 10 | 254 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,346 | 53 | 973 | 5.73 |
| observables and noise model (one observable, the prevalence, sigma 1; the formula is a rule of the model, counted in A) | 195 | 2 | 120 | `Loss_config.py` (the observable and its declared sigma) | 639 | 12 | 218 | 3.28 |
| measurements | 1,742 | 24 | 255 | `data/*.csv` + `Data.py` | 452 | 28 | 287 | 0.26 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,348 | 56 | 1,100 | 13.23 |
| visualizations | 257 | 2 | 187 | `Plots.py` | 1,000 | 19 | 477 | 3.89 |
| **total** | **3,031** | **51** | **958** | | **8,785** | **168** | **3,055** | **2.90** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,164 bytes, 140 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observable and its sigma | `Loss_config.py`: `Rahman_loss_config` | 9 |
| the 9 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Rahman_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Rahman_data` | 2 |
| the simulated years and the output grid | `Solver_settings.py`: `solver_settings_Rahman` | 3 |

Together 43 code lines, plus the reaction module (36 code lines) and one small data file (24 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.6x smaller in bytes than PEtab's (7,014 against 18,232; 1.0x after gzip). PEtab's SBML is 4.1x the module. The one condition that changes nothing needs no table here.
* **Estimation problem:** 2.90x the bytes of PEtab's tables (8,785 against 3,031). The measurement table is 1,742 bytes against 452 for the data file and its loader (PEtab repeats the observable id, both condition ids and the noise parameter on every row; here the observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 15,799 bytes against 21,263 (1.3x).
