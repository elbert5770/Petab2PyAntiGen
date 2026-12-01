# Froehlich_CellSystems2018: status and TODO

Last updated 2026-11-29. Nothing of this problem is committed. The PyAntiGen engine is unchanged.

The problem: a pan-cancer signalling network (1,396 species in 4 compartments, 2,686 mass-action reactions, 4,702 SBML parameters), 9,570 conditions (143 cell lines x
drug / stimulus settings), **9,169 measurements at time = inf (steady state)** of one observable, sigma 1, 4,231 estimated parameters (all log10, 0.01 to 100).

## Done

* **PEtab -> AMICI baseline** (scratch scripts `froe_*.py` in the session scratchpad; WSL `ubuntu-amici`, `/root/venv_petab`):
  * import without sensitivity code 253 s (0.8 GB), with it 1,108 s (0.7 GB peak); compiled models in `/root/amici_froe_nosens` and `/root/amici_froe_sens`;
  * steady state 0.28 s per condition on one thread (200 of 200 succeeded); `num_threads` gave **no** speed-up, parallelism has to be processes;
  * all 9,169 conditions at the nominal parameters in 984 s (12 worker processes, chunks of 50, model loaded once per worker, 2 GB each), 0 failures, against the benchmark's
    `simulations.tsv`: median 2.8e-8, 99th percentile 4.1e-5, max 1.6e-4 relative. Results: `/root/froe_nominal_amici.csv` in WSL and a copy in the scratchpad;
  * `newtonOnly` fails on some conditions (status -99); `integrationOnly` and `integrateIfNewtonFails` give the benchmark's values;
  * first-order steady-state sensitivities (Newton mode): 1.9 s per condition, 4,091 gradient entries, 1.9 GB peak (3 conditions, not yet checked against finite differences);
  * lesson: 20 workers x 460 conditions used 5 GB each and the kernel killed one (the pool then hangs): 12 workers, chunks of 50.
* **Module** `antimony_modules/Signaling/pan_cancer_Froehlich_CellSystems2018.py` (225 kB): tables of the 1,229 changing species (with the SBML's names), the 167 constant species and the 2,686
  reactions (`<N> <kind> <reactants> > <products> | <modifiers>`); the constants are not listed: `r<N>_<role>` is derived from the kind (the SBML's own display names, `k0`, `kd`, `kE1` ...).
  All 2,686 rate laws are rebuilt from the tables and match the SBML numerically (0 mismatches). A reactant enters a rate law once, or twice (`^2`), **whatever its stoichiometry**.
* **Constants species are parameters**: the 167 boundary species (ATP, genes, drugs) are factors of the rate laws, not species (a reaction would consume them). The 23 that conditions set default
  to 0 in the SBML, so the compact conditions store only the nonzero ones. One catalyst that no reaction makes (`SP_691_C3`) is a constant-0 parameter.
* **The observable is a ratio** (`scale * (12 weighted species) / (4 weighted species + 1)`), found because a first parse as a plain sum gave 3.15 for a condition whose AMICI value is 0.683.
* **Data files** (`data/Froehlich_CellSystems2018{,_celllines,_conditions}.csv`, 0.5 + 0.2 + 0.9 MB against PEtab's 18 MB conditions table), **parameters** (5,017 rows) and **initial conditions**.
* **Project** (`problems/Froehlich_CellSystems2018/`): Model_generate (0.6 s), Model_run, Modules (solver: untracked pre-equilibration of 1e5, then observe; Update_parameters sets the cell line's
  122 expression levels and the condition's constants; `build_experiment(conditions)` builds any subset; the optimizer's 4,231 names are derived from the reaction table).
* **Checks done so far**: generated model vs SBML at a random state: 1,222 of 1,228 species' derivatives equal (the other six only through the catalyst above); one condition to steady state in
  RoadRunner, SBML vs generated model: all species equal to 5e-10; **two conditions through PyAntiGen's engine equal the PEtab -> AMICI baseline to 6.5e-16 and 4.1e-6.**

## Blocker (decision needed)

**The engine takes about 45 s per replicate** (nearly all of it loading the 1,396-species model into Tellurium each time): the full 9,169-replicate experiment would take about 115 hours.

* [ ] **Choose**: (a) add model sharing across RoadRunner replicates to PyAntiGen's engine (committed separately, with tests); or (b) verify with a harness that loads the generated model once and
  loops over conditions (about 3-6 s each), and use the engine only on small subsets in the tests.

## TODO

* [ ] Tests, `tests/test_froehlich.py` + a `froehlich_petab` fixture in `tests/conftest.py`: the generated model's counts; every rate law against the SBML (numeric, no simulator); the 4,231
  estimated names equal PEtab's; the observable ratio; the data and the conditions (sparse settings vs `conditions.tsv`); derivatives vs the SBML at a random state (loads two models, about 70 s: mark it);
  the engine on 2-3 conditions against the stored baseline.
* [ ] **Store the baseline** (`/root/froe_nominal_amici.csv`, 9,169 rows) in `benchmarks/Froehlich_CellSystems2018/` so that the tests and the comparison do not need WSL.
* [ ] Verification sample: about 300 conditions (every cell line and every drug), PyAntiGen's model against the baseline, and against RoadRunner on the SBML for about 30 (a solver cross-check:
  `reference.simulate_petab` does not support `time = inf`; a small harness is enough).
* [ ] Benchmark: the objective at the nominal parameters on all 9,169 conditions with timings for each route (PEtab -> AMICI: 984 s on 12 processes); a **full-parameter fit is not feasible**
  (one gradient is about 4.8 h serial, probably 1-2 h on 12 processes). Check the AMICI gradient against finite differences on a few conditions and a few parameters (scan the step, as for
  Giordano and Fujita). Optional: fit the 159 observable parameters (16 weights, 143 scales) with the steady states held fixed (a hierarchical-style script, not an engine route: say so).
* [ ] Size comparison: `benchmarks/Froehlich_CellSystems2018/compression.py` (SBML 5.3 MB + conditions 18 MB against the module 225 kB + the data files 1.7 MB).
* [ ] Docs: README section, SKILL section (the next free one: 25 is Fiedler, 26 Elowitz, 27 Crauste, 28 Chen, 29 Bruno, 30 Brannmark, 31 Borghans, 32 Boehm, 33 Blasi, 34 Bertozzi, 35 Beer, 36 Bachmann, 37 Armistead, 38 Alkan), memory note. Pitfalls to write down: the ratio observable; constant species as parameters; a rate law that ignores the stoichiometry; a catalyst that
  nothing makes; AMICI `num_threads` does nothing here, workers need memory (2 GB each), `newtonOnly` fails; the engine's per-replicate model load; the PEtab `conditions.tsv` is 18 MB for 143 distinct
  expression vectors.
* [ ] Optional: species display names are in the module (131 kB of its 225 kB): decide whether to keep them in the module or in a separate file for the size comparison.
* [ ] Commit only when asked (new files: the module, `data/Froehlich_*`, `antimony_models/Froehlich_*`, `problems/Froehlich_*`, tests, benchmarks, docs).
