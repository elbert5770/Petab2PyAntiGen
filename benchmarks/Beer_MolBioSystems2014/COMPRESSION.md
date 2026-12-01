# How much does PyAntiGen compress Beer_MolBioSystems2014?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 4 reactions (sources of the four species: a rate of change each) among 4 species, one initial assignment (`Bac = init_Bac`), the lag rule and 8 parameters; its conditions table gives, for each of 19 conditions (a strain in an experiment), the names of the six estimated parameters it uses (6 columns). PyAntiGen's module is the 4 rates, the lag rule and the two observables; the conditions table is the same 19 rows, in which a name stands for an estimated parameter.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 8,245 | 224 | 224 | 1,551 |
| PEtab `conditions.tsv` | 2,737 | 20 | 20 | 388 |
| **PEtab, what is simulated: SBML + conditions** | **10,982 | 244 | 244 | 1,939** |
| Antimony from Tellurium (`sbmlToAntimony`) | 1,364 | 43 | 43 | 665 |
| ... without the `X is "name"` lines, annotations and notes | 935 | 33 | 33 | 459 |
| Antimony PyAntiGen generates (4 reactions, 3 rules, parameter and initial values) | 6,255 | 93 | 93 | 1,396 |
| PyAntiGen module: the reactions and rules (`bacterial_induction_Beer_MolBioSystems2014.py`) | 3,074 | 34 | 20 | 549 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 5,335 | 83 | 83 | 1,221 |
| + conditions table (`data/*_conditions.csv`, 19 rows) | 2,379 | 20 | 20 | 311 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,905 | 22 | 14 | 393 |
| + `Experiment._build_experiment` (the 19 replicates) | 801 | 15 | 15 | 373 |
| **PyAntiGen, what is simulated: all of the above** | **13,494 | 174 | 152 | 2,847** |

In bytes PyAntiGen's definition is 1.2x larger than PEtab's (13,494 against 10,982); after gzip 1.5x larger (2,847 against 1,939). Against the Antimony Tellurium writes from the SBML (935 bytes clean) the whole PyAntiGen definition is 14.4x as large (152 against 33 code lines); the Antimony it generates is 6.7x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (72 estimated on log10 scales: Bacmax, beta and tau of each of 19 experiments, ksyn, kdim and kdegi of each of 4 strains, init_Bac and the two standard deviations; bounds, nominal values; 72 rows) | 5,888 | 73 | 1,295 | `Optimizer_settings.py` (nominal values are in the parameters file) | 6,419 | 114 | 1,209 | 1.09 |
| observables and noise model (two observables, the culture and the reporter, one estimated sigma each; the formulas are rules of the model, counted in A) | 216 | 3 | 133 | `Loss_config.py` (the observables and their sigma rule) | 996 | 12 | 298 | 4.61 |
| measurements | 2,128,820 | 27,133 | 217,373 | `data/*.csv` + `Data.py` | 600,916 | 13,576 | 171,817 | 0.28 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 3,768 | 54 | 1,155 | 14.89 |
| visualizations | 5,464 | 43 | 474 | `Plots.py` | 1,569 | 26 | 683 | 0.29 |
| **total** | **2,140,641** | **27,265** | **219,417** | | **613,668** | **13,782** | **175,162** | **0.29** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,139 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition (their two sigmas are profiled by the engine) | `Loss_config.py`: `Beer_loss_config` | 8 |
| the 70 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Beer_fit` | 16 |
| the 19 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Beer_data` | 3 |
| the simulated 3565 minutes and the output every five | `Solver_settings.py`: `solver_settings_Beer` | 2 |

Together 44 code lines, plus the reaction module (20 code lines) and one small data file (13567 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 1.2x larger in bytes than PEtab's (13,494 against 10,982; 1.5x larger after gzip). PEtab's SBML is 2.7x the module. The conditions table has the same 19 rows as PEtab's.
* **Estimation problem:** 0.29x the bytes of PEtab's tables (613,668 against 2,140,641). The measurement table is 2,128,820 bytes against 600,916 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 627,162 bytes against 2,151,623 (3.4x).
