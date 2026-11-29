# How much does PyAntiGen compress Elowitz_Nature2000?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 16 reactions among 8 species: for each of the three genes (and the reporter) an mRNA that decays, a protein made from it that decays, and a Hill-repressed transcription, each written out with its own rate law. PyAntiGen's module states them as loops over the genes, with the repression ring as one table (Z represses X, X represses Y, Y represses Z); the one condition has no column and needs no table.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 23,405 | 665 | 665 | 2,166 |
| PEtab `conditions.tsv` | 40 | 2 | 2 | 53 |
| **PEtab, what is simulated: SBML + conditions** | **23,445 | 667 | 667 | 2,219** |
| Antimony from Tellurium (`sbmlToAntimony`) | 3,621 | 96 | 96 | 1,262 |
| ... without the `X is "name"` lines, annotations and notes | 2,664 | 60 | 60 | 895 |
| Antimony PyAntiGen generates (16 reactions, 1 rule, parameter and initial values) | 2,999 | 57 | 57 | 802 |
| PyAntiGen module: the reactions and rules (`repressilator_Elowitz_Nature2000.py`) | 3,855 | 44 | 29 | 748 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 979 | 33 | 33 | 557 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,025 | 14 | 8 | 334 |
| + `Experiment._build_experiment` (the one replicate) | 649 | 14 | 14 | 320 |
| **PyAntiGen, what is simulated: all of the above** | **6,508 | 105 | 84 | 1,979** |

In bytes PyAntiGen's definition is 3.6x smaller than PEtab's (6,508 against 23,445); after gzip 1.1x (1,979 against 2,219). Against the Antimony Tellurium writes from the SBML (2,664 bytes clean) the whole PyAntiGen definition is 2.4x as large (84 against 60 code lines); the Antimony it generates is 1.1x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (21 estimated, all log10 between 1e-5 and 1e3: the circuit, eight initial amounts, the readout and the sigma; 21 rows) | 1,321 | 22 | 529 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,345 | 42 | 985 | 2.53 |
| observables and noise model (one log10 observable, one estimated sigma; the formula is a rule of the model, counted in A) | 234 | 2 | 140 | `Loss_config.py` (the observables; their sigmas are profiled) | 548 | 9 | 177 | 2.34 |
| measurements | 3,926 | 59 | 535 | `data/*.csv` + `Data.py` | 1,443 | 63 | 636 | 0.37 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,199 | 51 | 984 | 12.64 |
| visualizations | 226 | 2 | 171 | `Plots.py` | 1,011 | 19 | 463 | 4.47 |
| **total** | **5,960** | **98** | **1,517** | | **9,546** | **184** | **3,245** | **1.60** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,943 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables and their sigma | `Loss_config.py`: `Elowitz_loss_config` | 7 |
| the 20 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Elowitz_fit` | 15 |
| the one replicate | `Experiment.py`: `_build_experiment` | 14 |
| which data belong to a replicate | `Data.py`: `load_Elowitz_data` | 2 |
| the simulated minutes and the output grid | `Solver_settings.py`: `solver_settings_Elowitz` | 2 |

Together 40 code lines, plus the reaction module (29 code lines) and one small data file (59 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 3.6x smaller in bytes than PEtab's (6,508 against 23,445; 1.1x after gzip). PEtab's SBML is 6.1x the module. The the one condition has no column, so it needs no table here.
* **Estimation problem:** 1.60x the bytes of PEtab's tables (9,546 against 5,960). The measurement table is 3,926 bytes against 1,443 for the data file and its loader (PEtab repeats the observable id, the condition id, the noise parameter and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 16,054 bytes against 29,405 (1.8x).
