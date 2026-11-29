# How much does PyAntiGen compress Fiedler_BMCSystBiol2016?

Two questions, measured separately. Sizes: bytes, non-blank lines, **code lines** (no comments or docstrings; for data files, the same as lines) and **gzip -9** bytes, the baseline any representation has to beat to claim it removed information and not only repetition.

## A. What is simulated

PEtab's SBML has 6 reactions among 6 species, a rule for k1max (a function of time), and **six initial assignments that write the steady state of the cascade as closed-form expressions of the parameters** (about 100 kB of the 137 kB). PyAntiGen's module is the 6 reactions, the clock and k1max, and the scaled observables with their sigma; the steady state is what a pre-equilibration reaches (to 1e-15), the species start at their totals, and an event switches the condition's inhibitor on.

| representation | bytes | lines | code | gzip |
| --- | ---: | ---: | ---: | ---: |
| PEtab SBML (`model.xml`) | 133,114 | 3,540 | 3,540 | 4,844 |
| PEtab `conditions.tsv` | 97 | 4 | 4 | 86 |
| **PEtab, what is simulated: SBML + conditions** | **133,211 | 3,544 | 3,544 | 4,930** |
| Antimony from Tellurium (`sbmlToAntimony`) | 8,198 | 67 | 67 | 1,378 |
| ... without the `X is "name"` lines, annotations and notes | 7,610 | 48 | 48 | 1,101 |
| Antimony PyAntiGen generates (6 reactions, 18 rules, parameter and initial values) | 2,738 | 66 | 66 | 862 |
| PyAntiGen module: the reactions and rules (`raf_mek_erk_Fiedler_BMCSystBiol2016.py`) | 3,979 | 48 | 27 | 698 |
| + value files (`_parameters.csv`, `_InitialConditions.csv`) | 968 | 37 | 37 | 553 |
| + conditions table (`data/*_conditions.csv`, 3 rows) | 78 | 4 | 4 | 75 |
| + hooks and events (`Update_parameters.py`, `Update_opt_parameters.py`, `Events.py`) | 1,281 | 19 | 12 | 375 |
| + `Experiment._build_experiment` (the 3 replicates) | 865 | 16 | 16 | 418 |
| **PyAntiGen, what is simulated: all of the above** | **7,171 | 124 | 96 | 2,119** |

In bytes PyAntiGen's definition is 18.6x smaller than PEtab's (7,171 against 133,211); after gzip 2.3x (2,119 against 4,930). Against the Antimony Tellurium writes from the SBML (7,610 bytes clean) the whole PyAntiGen definition is 1.1x smaller (96 against 48 code lines); the Antimony it generates is 0.4x as large as the clean one (it has no unit definitions, annotations or closed-form initial assignments; it multiplies by the volume the engine divides out, `V_Cyt *` in front of every rate).

## B. The estimation problem: PEtab tables against Loss_config, Optimizer_settings and the rest

Everything PEtab states besides the SBML and the conditions (which part A counts). `Experiment.py` here also holds the framework's dataclass; the PyAntiGen side contains things PEtab has no place for (the optimizer choice, an AMICI variant, solver tolerances).

| PEtab | bytes | lines | gzip | PyAntiGen | bytes | code lines | gzip | bytes ratio |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| parameters (22 estimated on log10 scales: the cascade's constants and the clock of k1max, eight gels' scales and two sigmas; bounds, nominal values; 25 rows) | 1,560 | 26 | 555 | `Optimizer_settings.py` (nominal values are in the parameters file) | 3,785 | 66 | 1,015 | 2.43 |
| observables and noise model (2 readouts; the noise of a measurement is a gel's scale times a sigma, rules of the model, counted in A) | 286 | 3 | 150 | `Loss_config.py` (the observables and their sigma rule) | 1,278 | 20 | 460 | 4.47 |
| measurements | 6,705 | 73 | 808 | `data/*.csv` + `Data.py` | 2,186 | 31 | 810 | 0.33 |
| problem definition and solver | 253 | 13 | 142 | `Experiment.py` + `Solver_settings.py` + stubs | 4,880 | 64 | 1,376 | 19.29 |
| visualizations | 550 | 7 | 210 | `Plots.py` | 1,582 | 27 | 687 | 2.88 |
| **total** | **9,354** | **122** | **1,865** | | **13,711** | **208** | **4,348** | **1.47** |

A fixed harness (`AntiGen_paths.py`, `Model_run.py`, `Model_generate.py`: 7,937 bytes, 133 code lines), the same for every model, has no PEtab counterpart.

### The statements themselves

| statement | where | code lines |
| --- | --- | ---: |
| the observables of a condition and their sigma | `Loss_config.py`: `Fiedler_loss_config` | 9 |
| the 22 fitted parameters, their bounds, start and scale (in constants above the function) | `Optimizer_settings.py`: `_build_Fiedler_fit` | 16 |
| the 3 replicates | `Experiment.py`: `_build_experiment` | 16 |
| which data belong to a replicate | `Data.py`: `load_Fiedler_data` | 5 |
| the pre-equilibration and the output grid of a condition | `Solver_settings.py`: `solver_settings_Fiedler` | 5 |

Together 51 code lines, plus the reaction module (27 code lines) and one small data file (19 lines).

## Summary

* **What is simulated:** PyAntiGen's definition is 18.6x smaller in bytes than PEtab's (7,171 against 133,211; 2.3x after gzip). PEtab's SBML is 33.5x the module. The conditions table is the inhibitor concentrations of the 3 conditions, as in PEtab, and the inhibitors become events.
* **Estimation problem:** 1.47x the bytes of PEtab's tables (13,711 against 9,354). The measurement table is 6,705 bytes against 2,186 for the data file and its loader (PEtab repeats the observable id, the condition id and a dataset id on every row; here an observable is a column). The rest is code that PEtab has no place for (the optimizer variant, the loss configuration, the solver settings).
* **Everything, harness excluded:** 20,882 bytes against 142,565 (6.8x).
