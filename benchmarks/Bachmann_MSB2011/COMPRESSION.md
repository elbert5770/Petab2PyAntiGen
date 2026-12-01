# How much does PyAntiGen compress Bachmann_MSB2011?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 36 reactions among 25 species in two compartments, 6 initial assignments (the concentrations that start from fitted parameters) and 37 parameters; its conditions table gives, for each of 36 conditions, eight numbers (the dose, three switches, four starting values). The scaled readouts are not in the SBML: they are 20 observable formulas in `observables.tsv` with 48 (observable, scale and offset) series named in `measurements.tsv`, which part B counts on PEtab's side; PyAntiGen's module has the 36 rates and the 48 series as rules (and 9 noise rules), so those rules are counted in A on its side. The conditions table is the same 36 rows.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 42,993 | 1,146 | 1,146 | 3,332 |
| PEtab `conditions.tsv` | 1,997 | 37 | 37 | 373 |
| **PEtab, what is simulated: SBML + conditions** | **44,990 | 1,183 | 1,183 | 3,705** |
| Antimony from Tellurium (`sbmlToAntimony`) | 7,066 | 174 | 174 | 2,162 |
| ... without the `X is "name"` lines, annotations and notes | 5,871 | 125 | 125 | 1,717 |
| Antimony PyAntiGen generates (36 reactions, 57 rules, parameter and initial values) | 18,010 | 260 | 260 | 3,492 |
| PyAntiGen module: the reactions and rules (`jak_stat5_cis_socs3_Bachmann_MSB2011.py`) | 10,853 | 126 | 96 | 2,013 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 5,492 | 142 | 142 | 1,971 |
| + conditions table (`data/*_conditions.csv`, 36 rows) | 1,420 | 37 | 37 | 278 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 2,482 | 28 | 19 | 543 |
| + `Experiment._build_experiment` (the 36 replicates) | 835 | 15 | 15 | 395 |
| **PyAntiGen, what is simulated: all of the above** | **21,082 | 348 | 309 | 5,200** |

In bytes PyAntiGen's definition is 2.1x smaller than PEtab's (21,082 against 44,990); after gzip 1.4x larger (5,200 against 3,705). Against the Antimony Tellurium writes from the SBML (5,871 bytes clean) the whole PyAntiGen definition is 3.6x as large (309 against 125 code lines); the Antimony it generates is 3.1x as large as the clean one, because the generator writes every species in a rate as `(X / V)` and multiplies by `V` again.

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (113 estimated on log10 scales and 2 fixed: 27 rate constants, equilibrium levels and initial concentrations, 74 offsets and scales of the readouts, 12 noise parameters; bounds, nominal values, one prior; 115 rows) | 8,403 | 116 | 2,252 | `Optimizer_settings.py` (nominal values are in the parameters file) | 7,588 | 148 | 1,525 | 0.90 |
| observables and noise model (20 observables with their transformation and noise formula; the 48 series' formulas are rules of the model, counted in A) | 3,045 | 21 | 504 | `Loss_config.py` (the observables and their sigma rule) | 2,623 | 28 | 697 | 0.86 |
| measurements | 55,360 | 542 | 7,048 | `data/*.csv` + `Data.py` | 35,083 | 555 | 7,590 | 0.63 |
| problem definition and solver | 207 | 11 | 128 | `Experiment.py` + `Solver_settings.py` + stubs | 4,460 | 65 | 1,400 | 21.55 |
| visualizations | 0 | 0 | 0 | `Plots.py` | 1,888 | 36 | 830 | none |
| **total** | **67,015** | **690** | **9,932** | | **51,642** | **832** | **12,042** | **0.77** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 8,238 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the series of a condition, each with its profiled noise parameter or the model's noise rule | `Loss_config.py`: `Bachmann_loss_config` | 9 |
| the 103 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Bachmann_fit` | 16 |
| the 36 replicates | `Experiment.py`: `_build_experiment` | 15 |
| which data belong to a replicate | `Data.py`: `load_Bachmann_data` | 7 |
| each condition's output times (an explicit list, its measurement times) | `Solver_settings.py`: `solver_settings_Bachmann` | 5 |

Together 52 code lines, plus the reaction module (96 code lines) and one small data file (542 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 2.1x smaller in bytes than PEtab's (21,082 against 44,990; 1.4x larger after gzip). PEtab's SBML is 4.0x the module. The conditions table has the same 36 rows as PEtab's.
* **Estimation problem:** 0.77x the bytes of PEtab's tables (51,642 against 67,015). The measurement table is 55,360 bytes against 35,083 for the data file and its loader (PEtab repeats the observable id, the condition id and the observable and noise parameters on every row; here a row is condition, time, series and value). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 72,724 bytes against 112,005 (1.5x).
