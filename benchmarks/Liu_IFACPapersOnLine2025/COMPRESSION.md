# How much does PyAntiGen compress Liu_IFACPapersOnLine2025?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML writes seven differential equations as rate rules on parameters (no species, no reactions) and one event; PyAntiGen's module writes the same equations as 14 reactions (growth of six kinds of cell as one loop, infection, the four stage changes as one loop, lysis, the release and the loss of virus) and the two rules of the observable and its noise; the event is in `Events.py`. The two conditions (a virus-treated tumour and a control) are a table of 2 rows here.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 11,422 | 375 | 375 | 1,233 |
| PEtab `conditions.tsv` | 67 | 3 | 3 | 65 |
| **PEtab, what is simulated: SBML + conditions** | **11,489 | 378 | 378 | 1,298** |
| Antimony from Tellurium (`sbmlToAntimony`) | 1,190 | 34 | 34 | 504 |
| ... without the `X is "name"` lines, annotations and notes | 1,054 | 32 | 32 | 427 |
| Antimony PyAntiGen generates (14 reactions, 2 rules, parameter and initial values) | 2,893 | 44 | 44 | 789 |
| PyAntiGen module: the reactions and rules (`oncolytic_virus_Liu_IFACPapersOnLine2025.py`) | 3,367 | 44 | 23 | 576 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 759 | 22 | 22 | 538 |
| + conditions table (`data/*_conditions.csv`, 2 rows) | 37 | 3 | 3 | 50 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,506 | 21 | 14 | 409 |
| + `Experiment._build_experiment` (the one replicate) | 749 | 15 | 15 | 361 |
| **PyAntiGen, what is simulated: all of the above** | **6,418 | 105 | 77 | 1,934** |

In bytes PyAntiGen's definition is 1.8x smaller than PEtab's (6,418 against 11,489); after gzip 0.7x (1,934 against 1,298). Against the Antimony Tellurium writes from the SBML (1,054 bytes clean) the whole PyAntiGen definition is 6.1x as large (77 against 32 code lines); the Antimony it generates is 2.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (9 estimated: 7 of the model, 2 of the noise; bounds, scale, nominal values; 9 rows) | 553 | 10 | 305 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,041 | 53 | 965 | 5.50 |
| observables and noise model (one observable; its noise is a rule of the model, counted in A) | 234 | 2 | 152 | `Loss_config.py` (the observable and its sigma rule) | 724 | 10 | 183 | 3.09 |
| measurements | 4,298 | 101 | 1,265 | `data/*.csv` + `Data.py` | 2,774 | 111 | 1,167 | 0.65 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,646 | 59 | 1,200 | 14.41 |
| visualizations | 244 | 3 | 168 | `Plots.py` | 1,097 | 20 | 502 | 4.50 |
| **total** | **5,582** | **129** | **2,032** | | **11,282** | **253** | **4,017** | **2.02** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,949 bytes, 134 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observable and its sigma | `Loss_config.py`: `Liu_loss_config` | 8 |
| the 9 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Liu_fit` | 16 |
| the one replicate | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Liu_data` | 4 |
| the simulated time and the output grid | `Solver_settings.py`: `solver_settings_Liu` | 3 |

Together 46 code lines, plus the reaction module (23 code lines) and one small data file (101 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.8x smaller in bytes than PEtab's (6,418 against 11,489; 0.7x after gzip). PEtab's SBML is 3.4x the module. The conditions are a table of two rows here as in PEtab (the virus the tumour starts with).
* **Estimation problem:** 2.02x the bytes of PEtab's tables (11,282 against 5,582). The measurement table is 4,298 bytes against 2,774 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here the observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 17,700 bytes against 17,071 (1.0x).
