---
name: Convert a PEtab problem to PyAntiGen
description: Workflow, conventions and pitfalls for replacing a PEtab v1 problem (SBML + tables) with a PyAntiGen project, verified against PEtab. Worked example problems/Zheng_PNAS2012.
---

# Convert a PEtab problem to PyAntiGen

Read `problems/Zheng_PNAS2012/` first: it is the worked example, and
`python -m petab2pyantigen stats ...` shows what the conversion saves.

## 1. Look at the model, not at the SBML

`python -m petab2pyantigen antimony <model.xml>` gives clean Antimony (Tellurium, with
`X is "name"` lines, annotations and notes removed; `comp` modules are flattened).
Read it for *structure*: which indices do the species and rate constants share
(`K27me<a>K36me<b>`, `k<ab>_<cd>`)? Which reactions are one pattern repeated? A
SBML function definition per reaction (`Function_for_v_17`) is PEtab-exporter noise; the
rate law is just the body. Do not translate reaction by reaction.

## 2. Conventions (PyAntiGen)

* species = `<species>_<Compartment>`; with isotopes `<species>_<isotope>_<Compartment>`.
* compartment names CamelCase, **no underscores** (SBML `default` -> `Default`);
  every compartment has an explicit `V_<Compartment>` parameter.
* species are substance-only (amounts); a rate law `k * [S] * V` is `MA` with prototype `k`.
* `RMA` with `"[k_forward, k_reverse]"` writes both directions of a reversible step.
* empty reactants / products: pass `""`.
* never hard-code numbers in a module; use parameter names. Values go in
  `antimony_models/<Model>/<Model>_parameters.csv`.
* keep PEtab's parameter and observable ids (`k00_01`, `observable_K27me0K36me0`), so every
  PEtab table row has an obvious PyAntiGen counterpart.
* one module file + class per problem, named after it (`methylation_<Model>.py`).

## 3. Where each PEtab piece goes

| PEtab | PyAntiGen |
| --- | --- |
| SBML reactions, rules | `antimony_modules/<Area>/<module>.py` (f-string loops, `add_reaction`, `add_rule`) |
| parameters.tsv nominalValue | `<Model>_parameters.csv` (`python -m petab2pyantigen emit`) |
| parameters.tsv bounds, scale, estimate | `Modules/Optimizer_settings.py` (`param_names`, `x0`, `bounds`, `parameter_scale`) |
| SBML initial values | `<Model>_InitialConditions.csv` (amounts, not concentrations) |
| conditions.tsv | `Modules/Events.py` (switches), `Update_parameters.py` (per-replicate values) |
| preequilibrationConditionId | an untracked first block in `Solver_settings.py`; shift data times by its length in `Data.py` |
| observables.tsv | assignment rules in the module + `Modules/Loss_config.py` |
| noiseFormula / noiseParameters | `"sigma_pool"` / `"sigma_block"` / `sigma_method: "fixed"` in the loss_config: see pitfalls |
| measurements.tsv | `data/<Model>.csv`, wide: one row per time, one column per observable |
| visualizations.tsv | `Modules/Plots.py` |

## 4. Verify -- always

`python -m petab2pyantigen verify --petab <dir> --project problems/<Model> --experiment <key>`
simulates both sides (PEtab: SBML + RoadRunner steady state; PyAntiGen: its engine) at the
nominal parameters and at random ones, and compares every observable and the log-likelihood.
Expect agreement of ~1e-8 or better. `tests/test_zheng.py` is the template for a regression test.

## 5. Pitfalls found on Zheng_PNAS2012

* **Do not trust `simulations.tsv`.** In the benchmark collection it can simply be a copy of the
  measurements (Zheng's is: chi2 ~ 1e-26). Check that the reference you compare with is real:
  at the nominal parameters chi2 == N if sigma was fitted (the MLE).
* **Pre-equilibration** to steady state is a long untracked block (relaxation time is
  1/(smallest eigenvalue); here dilution makes it ~ 1/inflowp). Switch the condition with an
  event at the block end and add that time to the data times.
* **One shared sigma.** By default the engine estimates one sigma per observable, which for
  15 observables x 4 points warns and over-fits. PEtab's single `sigma` in every `noiseFormula`
  is `"sigma_pool": "sigma"` on every observable entry of the `loss_config`
  (`Loss_config.py`, `SHARED_SIGMA`). Needs a PyAntiGen with `sigma_pool` (see requirements.txt).
  `sigma_block` on the loss element pools one observable across simulations; the two compose.
* **Import order in `Model_run.py`:** `import AntiGen_paths` before `Modules`, because the
  modules import `antimony_modules` and `AntiGen_paths` puts the repository root on `sys.path`.
* **libsbml:** a `Model` dangles once its `SBMLDocument` is garbage collected; keep the document.
* **AMICI (WSL):** put `/opt/venv/bin` first on `PATH` (SWIG 4.5.1 must match the one AMICI was built with;
  the system SWIG 4.2.0 gives "SwigPyObject has no attribute module" at load), and the PyAntiGen checkout on
  `PYTHONPATH`. Nelder-Mead ignores `analytic_gradient`; use L-BFGS-B (LM additionally needs known sigmas).
  A spec with `analytic_gradient` runs on AMICI without `--backend`.
  Levenberg-Marquardt (`ZhengLM`) is least squares, so every sigma must be declared (`sigma_method: "fixed"`); with a
  profiled or pooled sigma it stops at "no evaluable start". L-BFGS-B keeps the concentrated likelihood.
  Observables that are bare result columns (`observable_K27me0K36me0`) get an exact chain-rule gradient; an
  expression (`SF*pred`) or a callable observable falls back to ~600 finite-difference loss evaluations per gradient
  (~1.9 s on Zheng). Prefer assignment rules in the model over expressions in the loss config.
* **Direct AMICI as a yardstick:** `benchmarks/amici_direct.py` runs the untouched PEtab problem through AMICI
  (59 s for the Zheng fit); `benchmarks/<Problem>/run_all_fits.sh` + `compare_fits.py --problem <Problem>` score every route with PEtab's own objective. PEtab's explicit `sigma` must start near its ML value or the joint fit stalls; PyAntiGen's
  profiled (concentrated) sigma has no such problem.
* **`six`** is needed by Tellurium but no longer declared by it (it is in requirements.txt).

## 6. Pitfalls found on Zhao_QuantBiol2020 (conditions that are switches)

* **Conditions as 0/1 triggers.** PEtab can pick each condition's parameters and initial states with indicator parameters
  multiplied into SBML rules. Do not translate the rules: `emit.effective_condition_values(problem)` evaluates what each
  condition does (set its overrides, `reset()`), `emit.varying` lists what differs, and the independent columns become a small
  per-condition CSV that `Experiment.py` loops over, one replicate per condition.
* **Initial states in `Update_parameters` must be set on the species.** RoadRunner evaluates a species' initial assignment
  when the model loads, and the engine's order is reset -> `Update_parameters` -> fitted values -> hooks, so a parameter
  changed there does not reach an initial assignment that reads it.
* **A fitted name only a hook understands** (`R_Stage_I_Wuhan` -> `R` of one replicate): `Update_opt_parameters`. `verify.py`
  applies overrides the way a fit does, so this works there too; PyAntiGen's `member=` refuses a parameter a replicate does
  not read, which is why verify does not use it.
* **AMICI needs `"no_inputs": True`** on a replicate with no events (nothing clock-driven), or it asks for an input schedule.
* **AMICI used to see stale values** for plain parameters `Update_parameters` sets but no fit moves (a regional population),
  and to refuse data at the window's first time (day 0): the fit silently fell back to finite differences ("the analytic
  gradient failed N time(s)": look for that line). Both are fixed in PyAntiGen; check the log of any AMICI fit for it.
* **The reference must apply the first condition before the initial state is evaluated** (`reference.simulate_petab` does).
* **Several optima:** one start per route ends at different points; compare objective values, not only times.

## 7. Pitfalls found on Weber_BMC2015 (scale parameters, fixed noise, clock-driven inputs)

* **Observable scale parameters** (`observableFormula = signal * observableParameter1_y`, with `observableParameters` naming a
  fitted `scale_y`): write the observable as an assignment rule of the module (`yPKDpN0 := PKDDAGa_Cyt * scale_yPKDpN0`) and make
  `scale_y` an ordinary model parameter. It is fitted by name, with no hook. `reference.simulate_petab` substitutes the
  `observableParameter<i>_<obs>` placeholders from each measurement row.
* **Noise parameters that PEtab does not estimate** (`estimate = 0`, here the three "total" observables, with sigmas of 1e6 to 2e8):
  declare them in `Loss_config` with `"sigma_method": "fixed", "sigma_value": ...`. The estimated ones stay profiled. The two
  conventions differ by a constant (profiled `(n/2) ln(SSE/n)`, declared `n ln(sigma) + SSE/(2 sigma^2)`), and
  `benchmarks/compare_fits.py` scores each group the way its noise parameter is treated.
* **One noise parameter for an observable measured in several conditions** (`std_yPKDpN0`): the loss elements share a
  `"sigma_block": "<name>"`, which makes one sigma per observable across them. `sigma_pool` pools observables inside one simulation
  and does not do this: two blocks appear, the objective is off by ~10, and nothing fails. Check the engine's line
  "N block(s), M points, k parameters + S estimated sigma(s)" against PEtab's count of estimated parameters.
* **Inputs driven by condition parameters** (`u5 := piecewise(0, time - PdBu_time < 0, PdBu_dose)` with a flag, a dose and a time per
  condition): make the inputs plain parameters (0) that events set (`at (time >= T_PREEQUIL + 24): u5 = 1`) and put the conditions
  in `Events.py`. The six condition columns vanish from the model. Time restarts at the switch in PEtab, so the data times are
  shifted by the pre-equilibration length.
* **Replicate measurements** at one time are several rows of that (condition, time) in the data file (`emit.write_condition_data_csv`);
  a blank is "not measured" and the engine skips it.
* **A reaction that is always off** (`pu2 * u2` with `u2 := 0`) is dropped, with its parameter.
* **Pre-equilibration by integration** agrees with PEtab's steady-state solve at the nominal point and at most random points in the
  bounds, but this model is bistable and stiff in places: a few parameter sets make even the reference fail (CVODE
  "too much work") or land on another fixed point. Compare at several random sets and say which ones fail.

## 8. Pitfalls found on Sneyd_PNAS2002 (one shared sigma, a clean problem)

* **A power in a PEtab formula is `^`**, which Python reads as XOR: `reference._eval` translates it to `**`. Write it as `^` in an
  Antimony rule (`open_probability := (0.9 * A + 0.1 * O)^4`).
* **One noise parameter for every measurement across conditions** (`noiseParameters = sigma` on all rows): every loss element carries
  the same `"sigma_block"`, giving one profiled sigma for the whole problem (a per-replicate sigma, the default, is the wrong model).
* **A compartment with no species** (`default`) needs no volume parameter: pass `exclude=["V_Default"]` to `emit.write_parameters_csv`.
* **The benchmark's `simulations.tsv` can be wrong**: Sneyd's has two conditions swapped. Compare it by key (condition, time), not by
  row position (the tables are in different orders), and settle a disagreement with an independent implementation (AMICI's PEtab importer
  at the nominal parameters), not by editing the reference.
* **Time a warm AMICI run**: the first fit of a model compiles it (minutes); `benchmarks/` timings must come from a warm cache.

## 9. Pitfalls found on Smith_BMCSystBiol2013 (a 367-reaction network that is mostly one pattern)

* **Find the pattern before writing anything.** Normalise every species name in the reactions (a regex over the modification bits)
  and group the reactions by what they change; the `R<n>_<name>` rate parameters of one group are then a base value times a factor
  per modification (here 150 FOXO1 rate constants are twelve numbers: a base rate and 0.1, 0.5, 10, 22, 3 per modification). One
  loop plus a handful of named factors replaces them, and `tests/test_smith.py` checks every reaction (below).
* **A rate law in amounts needs the volume back.** PyAntiGen rewrites every species in a rate expression as a concentration,
  `X` -> `(X / V_Compartment)`, for every rate type (also `custom`). An SBML whose laws are amounts (substanceOnly species, a
  bimolecular `k * A * B`) therefore writes each species as `V_Compartment * X`; the module's `amounts()` does it in one place. The
  generated Antimony is then `V * (X / V)`: exact, and ugly. Compartment sizes enter this model once (R37r), as a ratio.
* **Species that no reaction changes are parameters.** Boundary species (`Ins`, `extracellular_ROS`, `Mt`), enzymes held constant
  (`PP2A`, `SCF`, `Proteasome`, `SGK`) and `E2F1` are parameters with the SBML's initial amount; a condition sets them in
  `Update_parameters.py` like any other parameter. Species and rules the observables and rates never use are dropped.
* **Events after the last datum are not simulated.** The SBML's insulin pulses end at `t_ins` (>= every measurement of the
  condition) and at 2880; `Events.py` is empty and `test_no_event_can_change_a_measured_value` says why.
* **The reference simulator had three gaps** (fixed in `reference.py`): `r.reset()` puts a constant global parameter back to its SBML
  value, so a condition's `k4` or `indicator_jnk` set before the reset was lost (`_reapply` sets them again after it);
  a species override must be an INITIAL value (`init(E2F1)`), and `resetToOrigin()` (not `resetAll()`) undoes it for the next
  condition; a species in an observable formula is its amount when the SBML says `hasOnlySubstanceUnits`. PEtab parameters that are
  not in the SBML (`sc_*`) are available to the observable formulas. Check the reference against `simulations.tsv` first (Smith's
  matches to 9e-8, so it is not swapped like Sneyd's).
* **A blank cell in conditions.tsv means "the model's own value"** (E2F1 is 300 where the table is blank, 150 elsewhere):
  `emit.effective_condition_values` resolves it, `emit.varying` finds the columns that differ, and a column constant over all conditions
  (`k4`, `kminus4`, `k_irs1_basal_syn`) belongs in the parameters file.
* **`noiseFormula = 1.0`** with no `noiseParameters` column and no noise parameter in the table: every sigma is declared
  (`sigma_method: "fixed"`), so nothing is profiled and LM works. `compare_fits.score` and `amici_direct` score that as a declared sigma.
* **Test the right-hand sides, not only the observables.** `test_every_rate_equals_the_sbml_at_random_states` loads the generated
  Antimony into RoadRunner and compares all 92 derivatives with the SBML's at random amounts (1e-11): a wrong factor in a rarely
  observed state shows up there and in no observable.
* **`python -m petab2pyantigen.verify --petab ...`**, not `python -m petab2pyantigen verify --petab ...` (argparse rejects the option
  after the sub-command).
* **AMICI and a `piecewise` threshold** (`piecewise(x - t, x > t, 0)`, the kinetics of Akt and PKC): AMICI integrates it as an event
  and CVODE sometimes fails where the state crosses the threshold ("root after reinitialization", status -99), whether it does is
  knife-edge in the parameters (a 1e-16 change decides it) and worse at tight tolerances. The fix is a looser solver tolerance tried in turn:
  `analytic_gradient: {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}`; `amici_direct.py` takes
  `--rtol --atol --retry`. Rewriting it as `(x + abs(x)) / 2` is exact but much worse: AMICI hangs on the sensitivities (the second
  derivative of |x| is a delta). A smooth `(x + sqrt(x^2 + eps^2)) / 2` (eps = 0.1 molecule against a threshold of 200: observables
  within 1e-4, objective within 0.4) integrates everywhere and made L-BFGS-B and LM converge from starts where the exact model's failed
  (one reached the lowest objective found); it is an option (`SMITH_PIP3_SWITCH_EPS`), not PEtab's model, so score its fits on the
  exact model (`fit_problem.py` labels the route "smoothed switch"). Look for "the analytic gradient failed N time(s)" in the fit log.
* **A gradient that is exact can still stall L-BFGS-B**: from one start PyAntiGen's L-BFGS-B ended after zero iterations (the line search
  steps to a corner of the box, objective 4e18, and then cannot recover) while its gradient equalled AMICI's exact one, and scipy's own
  L-BFGS-B on the same gradient converged. LM is the robust route here. Check a stalled fit against `amici_direct.py` before
  blaming the model.
* **LM can be discarded at the noise floor**: at an objective of ~2.4e4 the engine's default projected-gradient tolerance (0.01 nats)
  is below the noise of the integration, the steps are rejected, and the fit is reported "not converged" and not cached.
  `options: {"pg_tol": 2.0}` (1e-4 of the objective) fixes that; a fit that fails because every trial step failed to integrate is a real failure.
* **The reference can be the weak link**: RoadRunner cannot integrate the best LM parameters (CVODE too much work), AMICI can.
  `compare_fits` says so; check the number with AMICI's own likelihood (PEtab importer) instead of discarding the fit.
* **Budget the slow routes**: a RoadRunner evaluation of 36 conditions is ~1.4 s (Nelder-Mead budget 3,000 here, not 20,000), an AMICI
  gradient ~6 s; give each route a stated budget (`--max-evals`) and report "budget" where it ends there.

## 10. Pitfalls found on Schwen_PONE2014 (log10 observables, priors, initial amounts of fitted parameters)

* **`observableTransformation = log10`**: write the observable as a log10 RULE of the model (`observable_IR1 := log10(scale * (IR1 + IR1in + offset))`)
  and store the LOG10 of every measurement in the data file; the engine compares the two on that scale, which is PEtab's (normal noise on the
  transformed value). PEtab's density also carries the Jacobian `1 / (y ln 10)`, a constant of the data: `reference.log_likelihood` and
  `compare_fits.score` include it in -log L, the engine's NLL does not, and nothing that is fitted sees it. `verify.compare` compares an
  observable on its own scale (it transforms PEtab's simulation) and takes `column_of=` to pick the column from the whole measurement row.
  `tests/test_schwen.py::test_the_data_are_the_log10_of_petabs_measurements` checks that 10 ** column is PEtab's measurement.
* **One PEtab observable with per-series observable parameters** (`observable_Insulin` with `offset_nExpID1;scaleElisa_nExpID1;fragments;km_nExpID1`
  in one block of conditions and `..._nExpID2...` in another): one rule per series (`observable_Insulin_nExpID<k>`), each over its own
  parameters. Nothing is renamed at run time and every parameter is fitted by its PEtab name.
* **Two noise parameters, each shared by several observables AND several conditions** (`IR_obs_std` for three observables in seven
  conditions, `std` for the ELISA series in twelve): `sigma_pool` on the observable entries and `sigma_block` on the loss elements,
  together. Check the engine's line against PEtab's count: `2 block(s), 286 points, k=28 parameters + 2 estimated sigma(s) = 30`.
* **PEtab bounds an estimated noise parameter** (`IR_obs_std` <= 0.056); the engine's profiled sigma has no bound. At a poor start the ML
  sigma can be outside (0.109): `compare_fits.score` puts it on the bound (`sigma_at_bound`), `score(..., bounded=False)` is the engine's
  objective. At the optimum it is inside here, so the two agree.
* **Objective priors** (`parameterScaleNormal`, mean and sd in decades, on six rate constants): the engine has them only on the AMICI route,
  `analytic_gradient["priors"] = [{"param", "ref": 10**mean, "sigma": sd, "side": "both"}]`, so RoadRunner's Nelder-Mead optimizes the data
  term alone (they are small: sd = 3 decades). AMICI's own likelihood has none either: `amici_direct.py` adds `0.5 z^2` and its gradient.
  `reference.prior_terms` is PEtab's term. When checking a gradient against finite differences, hook `AmiciGradient.linear_gradient`,
  not `LossGradient.gradient`: the priors are added after the latter.
* **An initial amount that is an expression of fitted parameters** (`Rec1 = ini_R1`, `Rec2 = ini_R1 * ini_R2fold`): write the expression
  in `_InitialConditions.csv` (`Rec1_ExtracellularMedium,ini_R1`), so AMICI gets the initial assignment and differentiates it, and set the
  species again in `Update_opt_parameters` for RoadRunner (the engine resets the model BEFORE it sets the fitted values). A condition's own
  amount (`init_Ins`) is set on the species in `Update_parameters`; AMICI gets it as a fixed initial amount, which is right.
* **PyAntiGen bug found here (fixed in `Scaled_amici.py`)**: the AMICI runner read the initial state sensitivities from
  `model.get_initial_state_sensitivities()`, which in AMICI 1.1.0 puts the entries of every listed parameter in the FIRST parameter's slot
  once several are listed: the gradient with respect to `ini_R1` and `ini_R2fold` was exactly zero and the first parameter's was wrong.
  It now reads them from a run that stops at t0 (`tests/engine/test_amici_initial_sensitivity.py` in PyAntiGen fails without the fix).
  Any problem whose fitted parameters feed initial amounts was affected; check a new gradient against finite differences of the reference.
* **A condition measured only at t = 0** (the first dose): RoadRunner's `simulate` needs two times, and the engine a window longer than a
  point: the reference adds a second time, `solver_settings` simulates to one minute.
* **`parameter_scale` as a dict** (`{name: "lin" | "log10"}`) for a mix; `amici_direct.py` handles both (it used to refuse a `lin` parameter).
* **Species nothing observes and nothing reads** (`Uptake1`, `Uptake2`, running totals) are dropped with their reactions.
* **A small model is not made smaller by a loop**: here PyAntiGen's definition is 2.2x smaller than SBML + conditions in bytes but 3.1x LARGER
  than clean Tellurium Antimony; the saving is in the measurement table (36 kB of repeated ids against an 11 kB data file).
* **Where an AMICI gradient call goes (Schwen, 19 conditions, 0.43 s)**: AMICI 0.41 s, loss 5 ms, replay Jacobian 18 ms. Before `ParameterReplay.jacobian`
  had its selection-matrix check it was 0.25 s (57 RoadRunner replays per model per call) and a project that re-read its data CSV inside
  `Loss_config` per call cost 0.3 s more: cache anything a `loss_config` function reads (`functools.lru_cache`). Profile with `cProfile` around
  `AmiciGradient.linear_gradient` after one warm call; time a fit's s/eval only from a warm AMICI cache.

## 11. Pitfalls found on SalazarCavazos_MBoC2020 (a rule-based model exported as 618 reactions among species_1 ... species_75)

* **Recover the structure from the reactions, not from names** (the SBML has none; the display names were removed as noise). Group the reactions by their
  rate-law parameters and count: each group's size is a product of the state counts (324 dimerization reactions = 18 x 18 ordered pairs, 36 dissociations = 2 forms x 18 states, 24 adaptor
  bindings = 4 forms x 6 states with the site phosphorylated). The counts fix the state space (here 3 x 3 x 2 = 18 states x 4 forms + 3 free species = 75) before any labelling.
* **Prove the pattern, do not eyeball it**: `tests/test_salazar.py::_isomorphism` colour-refines the union of PEtab's and the generated reaction graphs from a few anchor species
  (reaction colour = its rate-law parameters, species colour = the colours of its reactions) until the partition is stable. A network without symmetry ends with every class one-to-one, which maps the
  anonymous species onto the named ones and lets every PEtab reaction be checked to have exactly one image. Plain propagation stalls on the donor / receiver symmetry; refinement does not. The same mapping lets
  the 75 derivatives be compared at random states.
* **Observables that are SBML assignment rules (sums of species)** are time-varying: the reference must read them at every output time (`r.getAssignmentRuleIds()` in the selections), not
  `r[...]` after the run. A time course that is constant at its last value is the symptom.
* **A number in `noiseParameters`** (0.67, 0.69 ...) is a sigma declared for that measurement: a `sigma_<observable>` column in the data and `"noise_column"` in the loss config; the engine scores
  `0.5 sum (r / sigma_i)^2 + sum ln sigma_i` (PEtab's likelihood without N/2 ln 2 pi) and every sigma is known, so LM works. `compare_fits.score` treats a numeric noise value as that point's declared sigma.
* **A species set by the condition** (`EGF = EGFconc * NA * Vextra`) is set in `Update_parameters` on the species, in molecules; species initial amounts that are expressions of fitted parameters (GRB2, SHC1 totals) go in
  `_InitialConditions.csv` (AMICI) and an `Update_opt_parameters` hook (RoadRunner), as in section 10.
* **The published parameters need not be the optimum**: here all AMICI routes found 350.321 against the published 350.647, on a bound. Compare against the best fit, not only PEtab's number, and use several starts.
* **`plot_fits.panel_keys`**: an observable that is a time course in one condition and a single time in others gets two panels (time course, dose response); a dose axis spanning two decades is logarithmic.

## 12. Pitfalls found on Raimundez_PCB2020 (170 pre-equilibrated conditions, 79 scaled observables, Laplace priors)

* **A condition parameter that is a constant 0 switches a whole sub-network off.** `METinh_level` is 0 in all 174 conditions, so the four species and ten
  reactions that need the MET inhibitor are never populated; they are not in the model (18 species, 57 reactions instead of 22 and 67), and the two parameters
  PEtab estimates for them (`KD_METinh`, `kdim_MMETinh`) change nothing and are not fitted. `test_what_the_conversion_relies_on_in_the_conditions` checks the
  facts the deletion rests on (the level is 0 everywhere, the pre-equilibration has every input off, the flags agree with the simulation condition).
* **Cell-line and medium effects stay as rules of condition flags**: `k := k__MKN1 * exp(HS746T * d_k__MKN1_2_HS746T)`. The flags (`HS746T`, `MKN1`,
  `hunger_medium`) are plain parameters that `Update_parameters` sets per replicate; AMICI differentiates the rules, nothing is rewritten.
* **Inputs after a pre-equilibration are events**: `EGF := 0.161 * EGF_level`, `at (time >= T_PREEQUIL): EGF_level = <level>` (PEtab's `piecewise(0, time < 0, 1)` is that
  switch); the 22 conditions that switch nothing on have no event and say `no_inputs` for AMICI. Pre-equilibrate for 100+ time constants (1e5 min here) and
  shift the data times by it.
* **The reference's steady state needed three fixes** (`reference._steady_state`, `simulate_petab`): (1) Newton (`r.steadyState()`) fails on a Jacobian made singular by
  species that only decay, so it integrates with a growing horizon until every rate is 1e-10 of its state; (2) a failed Newton solve leaves its last iterate in the amounts
  (restore them); (3) a steady state carries amounts like 1e-95, and CVODE cannot take its first step once an input is on (zero anything below 1e-20 of the largest), and
  continuing the integrator that found it can stall too: every condition starts from a freshly initialised model with the stored amounts. The steady states are computed once per
  pre-equilibration condition (4 for 170 conditions: 52 s became 2 s). The benchmark's own `simulations.tsv` is ~1e-5 off the true steady state, so it matches to 3e-5, not 1e-8.
* **79 observables with their own scale `s_<dataset>`** (one per blot): rules `<signal>_<dataset> := s_<signal>_<dataset> * signal_<signal>` in one loop, the scales ordinary parameters
  fitted by name (the replay Jacobian is then a selection matrix: fast). Each replicate observes ALL 79 (`Observed_species`), because AMICI's compiled model is fixed by its outputs:
  170 replicates then compile to 16 models, not 170 (`share_models`), and `prune_sensitivities` keeps AMICI to the parameters that can reach the replicate's own observables
  (a gradient call 37 s -> 16 s; the pruned gradient equals the full one to 3e-8 and finite differences of the reference to 1e-7 to 1e-5).
* **Priors the engine did not have**: 15 Laplace priors on linear parameters (location 0, scale 3: `|x| / 3`) and normal priors on log10 ones. `analytic_gradient["priors"]` takes
  `"kind": "laplace" | "normal"` for linear parameters now (a Laplace prior is not a sum of squares: no residual form, so no Levenberg-Marquardt and no FIM; the engine says so).
  `reference.prior_terms` and `amici_direct.py` have them too.
* **A long data file**: a wide one (one column per observable and per sigma, 160 columns, mostly blank) was larger than PEtab's own table; `condition,time,observable,measurement,sigma`
  with a pivot in the loader is half the size. Prefer it when each condition measures few of many observables.
* **Engine bug found by scoring the fits (fixed in `Multistart.AnalyticObjective`)**: with priors, the AMICI route's L-BFGS-B took its function value from the engine's objective,
  which has no priors, and its gradient from the AMICI gradient, which has them: scipy minimised a function that did not go with its gradient and stopped early ("converged" at NLL -4.86
  where the direct route found -9.37). The recorded `objective` was the data term alone, and re-scoring every fit with PEtab's objective (`compare_fits`) is what showed it. The value
  now includes `AmiciGradient.prior_value`. Check that a route's reported objective equals the reference score at its own parameters, priors included. The `objective` a fit records is the data term alone (the engine recalibrates it after the fit); the optimizer's own `res.fun` (printed as "res.fun was ...") carries the priors and equals the reference's total NLL.

## 13. Pitfalls found on Raia_CancerResearch2011 (compartments of 100 and 10, an estimated noise that depends on the signal)

* **Compartment sizes other than 1 show up in three places.** (1) A rate law is the SBML's own: `V_Cyt * k * Rec_Cyt` as a `custom` rate; the engine reads every species in a rate law as
  its concentration (`Rec_Cyt / V_Cyt`), so the SBML's `cyt * k * Rec` is copied as written. (2) A species named in a RULE is its amount (it is substance-only): an observable that PEtab
  states in concentrations is `X_Cyt / V_Cyt` there; with volumes of 1 (every earlier problem) the difference is invisible. (3) Initial amounts are the SBML's concentrations times the volume
  (`emit.write_initial_conditions_csv` does it); one that is a fitted parameter (`Rec_i = init_Rec_i`) is `init_Rec_i * V_Cyt` in `_InitialConditions.csv` for AMICI and set in
  `Update_opt_parameters` for RoadRunner. The rate test compares d(amount)/dt, RoadRunner's `getRatesOfChange`, with the species set as concentrations on the SBML side.
* **A reaction may not be named like a parameter** (`Rec_phosphorylation`): Antimony reads the rate's own name as a reference to itself. Prefix the reaction (`v_Rec_phosphorylation`).
  And `Model_generate.py` must be run after a module change: `verify` reads the generated text.
* **Constants in a rate law are parameters** (`2.265` converting the dose, `91` in both dephosphorylations): `IL13_conversion`, `dephosphorylation_factor` in the parameters file.
  A condition that is a level held from t = 0 (`il13_level`, no event) is set in `Update_parameters`; AMICI treats it as a fixed parameter.
* **PEtab's `simulations.tsv` need not use the problem's ids**: here `observableId` has no `observable_` prefix and the condition column is `simulationCondition`.
* **A noise that depends on the signal and has estimated parameters** (`noiseFormula = sd_abs + sd_rel * (observable formula)`, both estimated, one pair per observable): the engine
  had no such noise model (a sigma was profiled, declared, or known per point). It is now a loss_config key, ``"noise_variable": "<column>"``, naming a column of the simulation
  whose value at the data times is the sigma of each point. Put the formula in the model as a rule (`sigma_observable_X := sd_X_abs + sd_X_rel * observable_X`), the two `sd_` parameters
  are then ordinary fitted model parameters, AMICI differentiates the column, and the loss is `0.5 sum w (r / sigma_i)^2 + sum w ln sigma_i` with the sigma of the current
  evaluation. `Observed_species` must list the sigma columns. Its gradient has the extra chain `w (1 / s - r^2 / s^3) d s / d theta` (`tests/engine/test_model_sigma.py` in PyAntiGen);
  checked here against finite differences of PEtab's reference objective to 4e-8 at a perturbed start. It is not a sum of squares: no Levenberg-Marquardt.
* **The reference needs the signal in the noise formula**: `reference.noise_formula_of` finds the observable's own formula (or its id) inside the `noiseFormula` and evaluates it with the
  simulated value (`__y`), with a word boundary so that the observable `SOCS3` is not replaced inside `noiseParameter1_observable_SOCS3`. `compare_fits.score` then takes PEtab's full
  log-likelihood (`signal_noise`, `_score_signal_noise`): no noise parameter is profiled, they are parameters like the others.

## 14. Pitfalls found on Rahman_MBS2016 (a small epidemic model, one condition, a declared sigma, a poorly identified fit)

* **A compact model written as four loops over a stage list** (`STAGES = ("normal", "moderate", "weak")`): worsening and improvement are `zip(STAGES, STAGES[1:])` and its reverse, treatment and death one loop each; the force
  of infection is a rule built from the same lists. A reaction's name must not be a parameter's (`recruitment` vs `recruitment_rate` is fine; `treatment_rate` would not be).
* **Constants inside rules are parameters too** (`0.04` as `treated_transmission_relative`, the percent `100`).
* **A single condition that changes nothing** needs no conditions table, no `Update_parameters` work and no events; the data file is the plain wide one from `emit.write_wide_data_csv`, read without a condition column.
* **`noiseParameters = 1` in every row is a declared sigma**: `sigma_method: fixed, sigma_value: 1`. `compare_fits.score` already reads a number as a declared sigma; Levenberg-Marquardt is available.
* **A well-matched model can still be a poor optimization problem**: here the data are one smooth curve and 9 parameters, so many parameter sets give the same NLL (shifts of 0.9 decade at the same 0.0179), and L-BFGS-B ends in a local plateau (0.0200) or a bound corner (1.107)
  from two of five starts. The direct AMICI route does the same, start by start: when the engine and the direct route agree seed by seed, a poor optimum is the landscape's. Run five starts, and prefer LM when the sigma is declared.
* **`plot_fits` dense figure with few panels**: it assumed four columns and a legend beside the panels; with one panel and 18 routes the legend overlapped the axis. The legend now takes inches under the panels and the figure is at least 8.5 inches wide.

## 15. Pitfalls found on Perelson_Science1996 (a species named like its compartment's volume, a simulations.tsv at other parameters)

* **A species `V` in a compartment named `default` collides with the volume parameter `V_Default`.** Rename the species (`Virus`) and keep the SBML id in a comment; the PEtab observable id stays as it is. The
  default compartment of an SBML export is `Default` in PyAntiGen, and every compartment with species has its `V_<Compartment>` parameter.
* **`simulations.tsv` need not be a simulation at `parameters.tsv`'s nominal values.** Here it is at the fitted values (c = 1.8639, delta = 0.6579), the nominal ones being the original paper's (2.06, 0.53); the log10 sum of squares
  between the reference and the file is 6e-13 at the fitted ones and 0.10 at the nominal ones. When a comparison with that file fails by tens of percent and everything else agrees, fit the reference to the file (`scipy.optimize.minimize` over
  the estimated parameters) before suspecting the conversion; the test says so and checks both.
* **Irregular measurement times** (0.105, 0.169, 0.282 ...): the output grid is the greatest common step of the times (0.001 d, 6,974 points); the loss interpolates the simulation at the data times, which are then grid nodes.
* **A joint (theta, sigma) objective can stall L-BFGS-B where the profiled one does not**: PEtab straight through AMICI stopped after two evaluations from two of five starts (`ABNORMAL: `), while PyAntiGen's profiled sigma converged from all five.
  `amici_direct.py` starts the noise parameter at its ML value for the starting parameters (0.2 to 0.45 here); why the line search then fails was not investigated.
* **`plot_fits` footers wrap** (`wrap=True`): the long note about the published parameters ran off the figure.

## 16. Pitfalls found on Oliveira_NatCommun2021 (a piecewise rule of time with a fitted switch, a condition that disables a switch)

* **A condition parameter that is a constant 0 can disable a whole branch** (`beta_2_multiplier = 0`: `beta_2 * 0 + beta_1 * (1 - 0)`): the two parameters of that branch, `t_2` and `beta_2`, are estimated by PEtab and change nothing. Leave them out of the model, check the
  fact in a test (the condition value, and that moving them moves nothing in the reference), and say so in the module. `compare_fits` and `amici_direct.py` still carry them as free coordinates of the direct route.
* **A piecewise rule of time stays a piecewise rule**: `beta := piecewise(beta_0, time < t_1, beta_1)`. The engine finds it as a time discontinuity (`[events] ... resolved against: t_1`) and AMICI's gradient with respect to the fitted switch time is right (checked
  against finite differences of the reference). No event is written by hand.
* **A rate rule on a boundary species** (`Cumulative_cases' = rate`) is a species with a source reaction `-> Cumulative_cases` at that rate; its initial amount is an expression of fitted parameters like any other.
* **RoadRunner's `getRatesOfChange()` need not be in the order of `model.getFloatingSpeciesIds()`** (it was not for this SBML, whose species are listed in another order than the stoichiometry's): read a rate by name, `r["Exposed'"]`, in a test that compares derivatives.
* **Counts with a declared sigma make huge NLLs**: sigma 1 on cases in the thousands gives 1e7 at the published parameters and 6e10 at a perturbed start. The engine treats a value at or above 1e10 as a failed evaluation (the sentinel is the same number): L-BFGS-B starting there gets a zero gradient and "converges" at
  iteration 0 (the engine now prints a warning; the benchmark uses the starts below the wall and says which). `verify` needs `--rel-tol` for such values (its default absolute 1e-6 fails at a relative 5e-9).
* **`emit.write_wide_data_csv` and a measurement table without `preequilibrationConditionId`**: the column is optional in PEtab v1 (it was assumed).
* **Levenberg-Marquardt is the route to use when every sigma is declared**: from five starts it reaches the same NLL (7794.673) where L-BFGS-B, direct or through PyAntiGen, stops on a plateau from two.

## 17. Pitfalls found on Okuonghae_ChaosSolitonsFractals2020 (a model parameter named like the noise placeholder)

* **A model parameter named `sigma`** (a rate constant here and in Zhao) collided with `compare_fits`'s habit of treating the name `sigma` as a noise parameter that it profiles out: it was dropped from the reference simulation, so every fit's `sigma` was scored at its nominal value. It showed as a
  disagreement between the engine's objective and the reference's at a PERTURBED start (568 against 713) and a gradient off by 2x, while the nominal point matched exactly. `noise_names` now reserves `sigma` only when the SBML has no parameter of that name. When an objective check passes at the nominal point
  and fails at a perturbed one, look for a parameter the scorer leaves out; compare the two simulations parameter by parameter (the nominal point cannot tell).
* **Conditions that switch interventions off** (`eps = delta = 0`, overriding the SBML's `eps = 0.8`): the factor is 1; leave both out of the model and say so (and test the condition). The SBML's own value (0.8) must NOT be used: the reference applies the condition.
* **Two observables with one noise parameter each** are two profiled sigmas, one block per observable, with no extra configuration (`k=14 parameters + 2 estimated sigma(s) = 16`).
* **A problem with several optima**: five starts gave 299.8, 300.1, 313.9 .. 321.7 and a plateau at 544.9, for PyAntiGen's and for the direct AMICI route alike; three starts ended with every parameter about 3.9 decades from the published ones after 2 evaluations (apparently a corner of the box in log10 space; not examined). Report the spread, not one number, and
  compare against the best fit over all routes as well as PEtab's published value.
* **`plot_fits` titles shrink for a long problem name** (the title ran off the figure).

## 18. Pitfalls found on Lucarelli_CellSystems2018 (a combinatorial SMAD network, 65 observables, 16 conditions, noise in the noiseFormula)

* **Rate constants fixed at 0 delete species.** Nine constants (`khomo2`, `k_223`, `k_on_u`, ...) are fixed at 0 with `estimate = 0`, so eight of the SBML's eleven trimers are formed by nothing and start at 0: they, and 19 reactions, are not in the model
  (33 species and 57 reactions become 25 and 40). `test_what_the_conversion_relies_on` checks the constants and that the SBML keeps the eight at exactly zero in every condition at random parameters. Find these by listing the parameters with `estimate = 0` and
  nominal 0 first: here they were 9 of the 33 fixed ones.
* **A combinatorial network is a loop over multisets of subunits.** A trimer is named by its subunits (`ppS2_ppS3_S4`); its formation is mass action with the subunits' multiplicities, and each phosphorylated kind loses its phosphate and the complex falls apart at `n * S_dephosphos`
  (n = how many of that kind it holds). The 24 gene reactions are one loop over `A..L`.
* **Observable formulas that count subunits are generated, not copied**: the pool (the species that contain the precipitated protein), a numerator (the subunits of one state or one protein) and a denominator (the subunits of that protein, or the pool weighted by size) reproduce
  47 of the 52 immunoprecipitation formulas (including the `molecules_per_cell` ones, which are the count itself). The other five are an experiment variant (`ratios`: the denominator counts S2 and S3 subunits only; two formulas) and a PEtab quirk (in the combined S2/S3 precipitation of `complexes_all`
  the complex `ppS2_ppS3_S4` weighs 4 where its three subunits give 3, and counts 2 S4 where one is there; three formulas). Check every generated rule against PEtab's formula numerically at random species values with the dead species at 0 (`test_each_observable_rule_equals_petabs_formula`): a formula
  that treats a dead species differently (here `S2IP_tS4` omits `2*S2_S4_S4` from its numerator but not its denominator) matches only when the dead species are zero.
* **A compartment other than 1 and a rate law**: rules need `X_Cell / V_Cell` for a concentration, rate laws need the plain species name: the engine divides by the volume itself, and writing `(X/V)` there divides twice (`((X/V)/V)` in the generated Antimony; the nominal check agrees only by luck of V = 1).
* **Conditions that start a species at a fitted parameter** (`init_S2 = S2tot` in 7 conditions, a number in the others): make the number and a flag model parameters (`init_S2`, `S2_from_total`), write the initial amount as `(flag * S2tot + (1 - flag) * init_S2) * V` in `_InitialConditions.csv` (AMICI differentiates it: the gradient with respect to `S2tot` matches finite
  differences), and set the species in BOTH `Update_parameters` (the model's own values, for a simulation at the nominal point: otherwise the amounts are 0, the IP fractions 0/0 and `verify` shows NaN at the nominal point but not at random ones) and `Update_opt_parameters` (the fitted values, at every step of a fit).
* **Replicate measurements** (594 (observable, condition, time) triples with up to 18 values): a long file `condition,time,observable,measurement`; the loader gives each replicate its own row (`cumcount`). A gene's value is stored as log10 (PEtab's observable is log10-transformed); the observable rule is `log10(gene / V + gene_offset)`.
* **A noise parameter that is the whole noiseFormula** (`sd_Bmp4_nExpID100`, one per gene observable) and no `noiseParameters` column: `compare_fits._noise_ids` and `score` group by the noiseFormula string, `amici_direct.py` starts each at its ML value for the starting parameters and counts only their points in `N_EST`. The loss shares each gene's sigma across the
  conditions with `"sigma_block": "all"` on every loss element (a block per observable: 65 blocks, 53 of them declared).
* **A condition measured only at t = 0 breaks the solver-grid arithmetic** (`t_end // g` = 0): simulate for one more step.
* **The reference simulator reproduces `simulations.tsv`** (653 distinct points, 2e-7); this file's rows are not in the measurements' order, so match on (observable, condition, time).

## 19. Pitfalls found on Liu_IFACPapersOnLine2025 (rate rules and no reactions, an event on the state, a condition that overrides an initial assignment)

* **A model of rate rules on parameters** (`U' = ...`, no species, no reactions): write each equation's terms as reactions on species of a compartment of size 1 (growth as a source reaction `-> X` with a possibly negative rate, a loss as `X ->`, a transfer as `X -> Y`, a term that uses up another variable as part of the reaction `U + V -> I_1`). The ODEs are the same;
  a `V` that is a state is renamed (`Virus`) so that it does not collide with the volume `V_<Compartment>`.
* **The reference read a rate-rule variable only once**: `simulate_petab` now selects variables with rate rules at every output time (`getRateRuleIds`), as it does those with assignment rules. Symptom: every time point equal to the last, in both conditions.
* **A condition may override a parameter that has an initial assignment** (`u_2 = 1 * 1e9` in the SBML, `u_2 = 0` in the control): RoadRunner re-evaluates the assignment at every reset and refuses `init(u_2)` for it, so the condition's value was lost (the control behaved like the treated tumour). `reference._sbml_for_conditions` removes the initial assignments of the
  parameters the conditions table sets. In the project the condition's value is a model parameter set in `Update_parameters` and the amount is `Virus = u_2` (an initial assignment for AMICI, a species set in `Update_parameters` and `update_opt` for RoadRunner).
* **A state-triggered event** (`U < 1e-8 -> U = 0`) goes in `Events.py` as `at (U_Tumor < U_extinction): U_Tumor = 0` with the threshold a parameter. The RoadRunner route reports the trigger as "could not be resolved" (block splitting falls back to a wall-clock cap) and carries on; the AMICI route used to refuse the model and now keeps an event that reads no clock and has no delay (`scaled_time`). Check the objective and the gradient at a parameter set
  where the event is in play (here a large `psi`), not only at the nominal one.
* **A noise that is `sqrt(sigma_a^2 + (sigma_b y)^2)`** is a model rule (`sigma_<obs>`) read by `noise_variable`, as for `sd_abs + sd_rel * y` (Raia): the engine's `noise_variable` takes any formula of the observable and parameters.
* **The data file keeps 12 significant digits** (`%.12g`): compare measurements at 1e-10, not 1e-12.
* **petab / sbmlmath mismatch in the direct route**: `import_petab_problem` fails in `sympify_sbml` for a model with an initial assignment on a parameter (`'ASTNode' object has no attribute 'getMath'`); `amici_direct.py` re-parses the formula and hands sbmlmath a holder. A failing direct route aborted the whole benchmark script (`set -e`) after the first PyAntiGen fit: look at the log's first Traceback when fewer fit files appear than expected.

## 20. Pitfalls found on Laske_PLOSComputBiol2019 (non-integer stoichiometries, COPASI aliases, a noise that is a constant times a fitted parameter)

* **Stoichiometries**: pass reactants and products to `rxn` as lists of `"n species"` tokens (`8.5 P_M1`, `8 Vp_cyt`); bracketed terms produce invalid Antimony. Check the reaction count against the SBML's and the 34 rates against the SBML's at random states.
* **COPASI aliases** (`ModelValue_N` with an initial assignment `= k_syn_P`) are not model quantities: write the derived constant as a rule on the real parameter. RoadRunner evaluates their initial assignments from the parameter's ORIGINAL value, so a condition's override (or a fitted value) is ignored in the reference; `reference._sbml_for_conditions` turns an
  initial assignment of a constant on other parameters into an assignment rule. Symptom: reference and `simulations.tsv` disagree in the condition that overrides the parameter only.
* **Noise `c_i * noiseParameter`** (per observable constant): model rule `noise_<obs> := c * scale_sigma` read by `noise_variable`; `c` goes in the module (`FRAC_NUC_SD`) and must be read off PEtab's `noiseFormula`, never invented. In `compare_fits.score` the profiled path uses residuals `r / c` plus `ln c` (`_noise_multipliers`).
* **Estimated noise parameters in the fit**: the fit has PEtab's FULL likelihood, so the published point must be compared with its sigmas profiled AND `n/2` added per profiled group (`profile_const`); otherwise the published row looks 21 units better than it is. `score(..., profile_noise=True)` forces the profiled path.
* **A direct PEtab -> AMICI start can return NaN at a trial point and stop at 2 evaluations** (`ABNORMAL`); that is the direct route's lack of a retry, not the problem. Seeds that start well recover; report them as failed starts.
* **Nelder-Mead on RoadRunner does not converge for 13 parameters with 5 sigmas**: use the AMICI gradient routes as the benchmark's reference.

## 21. Pitfalls found on Lang_PLOSComputBiol2024 (a rule-based network: 669 reactions, 294 parameters, 9,600 points)

* **Do not transcribe a rule-based SBML: derive the module's tables from it and check them.** Group the reactions by rate constant, find the ones that repeat in two compartments (here 234 with the same constant) and write them once; find the families with a regular parameter naming (the nuclear pore: `kImIm<species>_1`, with a rule for the names: a number between underscores loses the first one). Species get short names with the SBML's own
  beside them. Check (1) the multiset of (constant, reactants, products) equals the SBML's, (2) every derivative equals the SBML's at random states, (3) **reaction names are unique**: two families that numbered their reactions the same overwrote each other and the model silently lost 71 reactions (the symptom was a small, slowly growing difference in a few species).
* A reaction whose rate constant is an SBML parameter that PEtab does not mention and that is 0 (`_rateLaw1`) is dead: leave it out and say so.
* **Compartments**: the engine reads a species' compartment from the last `_` segment of its name (`CycA_Nuc`), divides species by their compartment's volume in rates, and the SBML's kinetic laws multiply by the reaction's compartment: put the volumes the SBML does not divide by back (`V_rxn * Π V_(species' compartment)`; the pore protein's compartment has size 0.009).
* **Explicit output times** (a movie's frames): `{'observe': {'start': t0, 'end': t_end, 'times': [...]}}` and `settings['variable_step_size'] = False` at the TOP of the settings (RoadRunner refuses explicit times with a variable step; the first attempt fails, and the engine's retry loosens the tolerances to 1e-9, which is an error of 1e-6 that no test sees until `verify` is run against a tight reference). The
  gradient code reads `start` and `end` of every block.
* **Initial amounts that are estimated parameters** (97 of 124): `InitialConditions.csv` holds the parameter's name (AMICI differentiates through it), `Update_opt_parameters` sets `r[species] = parameters.get(p, r[p])` for RoadRunner. A log10 coordinate needs a positive lower bound: where PEtab's is 0, keep it linear.
* **A published point on the boundary** (log-scale constants at 0, a scale above its bound): start the fit at the nominal values clipped into the bounds, and score the published point as it is. Check the engine's objective against the reference at the clipped start, not at the nominal.
* **`uniform` prior** inside the bounds: a constant (`ln(b - a)`); no gradient. PyAntiGen has no such prior and needs none.
* **Forward sensitivities of a switch-like oscillator**: CVODES fails its error test (status -3, a step of 1e-10 of the time) on the sensitivities of hundreds of parameters at a sharp switch, though the states integrate in 0.3 s. Give the sensitivities their own tolerances: `analytic_gradient` `fsa_rtol: 1e-4, fsa_atol: 1e-6` (and `amici_direct.py --fsa-rtol --fsa-atol`); a gradient then costs ~30 s for 294 parameters
  (the loose pairs of `retry` do not help: they were tied to the states'). Compare the AMICI gradient with finite differences of the reference to ~1e-6 of the largest component.
* **When the analytic gradient raises, the engine falls back to finite differences without stopping** (`[opt] the analytic gradient failed N time(s) and was replaced by finite differences`): with 294 parameters that is 294 evaluations per gradient and turns a 30-second gradient into minutes. Read that line; a fit that is slow for no visible reason has hit it.
* **A standalone AMICI run of the engine's compiled model** needs `sched_a0` and `sched_a1` (both 0 by default: the ODE then does not move at all). A test that "passes in 1 second" at the defaults has tested nothing.
* **The reference simulator in WSL (`/root/venv_petab`) is ~100x slower than on Windows** for this model (18 minutes against 11 s a score): do the finite differences on Windows, with the AMICI gradient saved from WSL.
* **A perturbed start (10^U(-0.3, 0.3) on 294 parameters) can be a pathological point** (NLL 624,714 against -11,560 at the nominal): one AMICI gradient there did not finish in 70 minutes. For a problem like this run the nominal start, and say so.

## 22. Pitfalls found on Isensee_JCB2018 (inputs switched on at times, a conserved-moiety steady state, a sigma that is a product of fitted parameters)

* **The reference's steady state: RoadRunner's `steadyState()` leaves `conservedMoietyAnalysis` ON when Newton fails** (conserved totals make the Jacobian singular). Afterwards `getRatesOfChange()` has one entry per independent species (21 of 25) and `getFloatingSpeciesAmounts()` is in another order than `getFloatingSpeciesIds()`: a steady state found that way is garbage that satisfies its own convergence test (`pAC = 1`, `PDE = 0.005`, observables 2.8 times too large). `reference.simulate_petab` now sets `r.conservedMoietyAnalysis = False` (the model reloads), starts again and integrates. **Compare the reference with the benchmark's `simulations.tsv` before anything else** (here PyAntiGen matched it exactly and the reference did not: that is how the bug was found).
* **`piecewise(0, time - t0 < 0, 1)` with a condition's own t0 is a jump CVODE cannot step onto at tight tolerances** (CV_TOO_MUCH_WORK a hair before t0 in 70 of 123 conditions). The reference stops 1e-9 short of each positive condition parameter named `*time*`, sets the model time and restarts. In PyAntiGen the same switch is an event at `T_PREEQUIL + t0` (`float(level)` in the event text, so the line reads `Fsk = 10.0`); RoadRunner prints "t + h = t" warnings at `t = 100060.000000001` (harmless: the sum of 1e5 and a time loses 1e-11).
* **Dead sub-networks**: a species that starts at 0 and is made only by reactions whose constant is 0 (`kp_AC`, `kf_PDE_Csub`: model values, not PEtab parameters) is not in the model, nor are the reactions that read it. State the facts in a test (`test_what_the_conversion_relies_on_in_the_model`: the constants are 0, the species start at 0, exactly the eight reactions touch them, no rate law or observable reads the unused condition column). A species that no reaction changes any more (`PDE`) is a parameter: a species that appears only in rate laws is not declared by the generator ("Found 21 unique species" is the check).
* **A noise formula of fitted parameters** (`noiseParameter1 * s_pRII_global * rho`) is the model's own rule `noise_<observable>` (`noise_variable`), the dataset's scale in it included. `compare_fits` must score it with PEtab's full likelihood (`signal_noise` is True for a formula of estimated parameters): the measurements table lists `s_pRII_<dataset>` under `noiseParameters`, and the tool would profile it out as a noise parameter and simulate with its nominal value whatever the fit says.
* **One observable per dataset when each condition has one**: `observableParameter1 = s_pRII_<dataset>` differs by experiment, so write the observable as a rule per dataset, give the data file a column per observable, and map a PEtab measurement to its column with `verify.compare(column_of=...)` (the row's `observableParameters`). The benchmark's `simulations.tsv` has its own long observable ids (`pRII_Microscopy__s_pRII_...__condition__preequilibration`): align by (id prefix, condition, time, observableParameters, k-th occurrence).
* **Nominal values at the optimum**: the published point is the optimum of this objective, so a fit from it stops after 3 evaluations (L-BFGS-B) and says nothing. Run a perturbed start (seed 1) as well and give it a budget (400 evaluations = 45 minutes here); at about 100 the AMICI route's data term was still 3376.8 against 3318.1 at the optimum.
* **The AMICI route's pre-equilibration cache is disabled when the pre-dose state depends on fitted parameters** (it always does for a steady state): each condition integrates its pre-equilibration again, 5.8 s per evaluation for 123 conditions here. 13 compiled models for 123 conditions (`share_models`: which inputs an event sets).

## 23. Pitfalls found on Giordano_Nature2020 (piecewise constants of time, a gradient that was wrong at AMICI's usual tolerances)

* **Rate constants that are piecewise constants of time stay piecewise rules**: `alpha := piecewise(alpha_0, time <= t_4, alpha_4, time <= t_22, alpha_22, time <= t_28, alpha_28)`, the dates fixed parameters (`t_<day>`), written from a table (parameter, last day) in a loop. The engine finds the discontinuities (check the line `[events] ... 5 time discontinuity(ies) from 0 event(s) and 14 time-based piecewise rule(s)`). Test the rates at a time inside every piece: `model.setTime(day)` on both the SBML (RoadRunner) and the generated model re-evaluates the rules; one random state at one time would test one piece.
* **Pieces that act after the data, and conditions nobody measures**: the data end at day 45, the SBML's last values act from day 50 (`*_50`, set by five prediction conditions of which only one has measurements). They are not in the model; say so, and state the facts in a test (the measurement time maximum, the conditions with measurements, the `*_50` not estimated). **Look at what a condition sets against the SBML**: here `pred1` sets `mu_50` = 0.08 where the SBML has 0.008, a slip in the benchmark; a test that asserts "the condition's values are the SBML's" fails and tells you.
* **PEtab's own measurement times**: the table has 3.99 where day 4 should be. A daily grid (`n_points`) cannot hold it and `verify.compare` raises "no PyAntiGen output at t = 3.99": use explicit `times` and `variable_step_size = False` at the top of the settings (as in section 21).
* **AMICI's tolerances must suit the states' scale**: with states that are fractions of a population (1e-6 and below), the usual rtol 1e-8 / atol 1e-10 gave a gradient with the wrong sign for the largest component at a fitted point (+608 against -339 per decade) while it was right at the nominal and at the starting point (2e-5). The fit "converged" after one iteration with a true gradient of norm about 500. Use atol well below the smallest state (rtol 1e-10, atol 1e-14, and a retry ladder that is as tight: `[[1e-9, 1e-12], [1e-8, 1e-11]]`); **too tight is worse** (1e-12 / 1e-22: "CVODE routine CVode returned a root after reinitialization ... the initial step-size after the event is too small", then a gradient of zeros without the fit stopping). Check by scanning the tolerance and comparing the gradient with finite differences, at the nominal point, at the start AND at the point a fit stopped at.
* **A finite-difference gradient needs a scan of the step where the curvature is large**: at the stopped point the central difference gave -299 (h = 1e-4 decade), +1,247 (1e-3), and converged to -338.7 only at 1e-6, where the AMICI gradient at tight tolerance gave -338.7. One step size misled the first diagnosis. The objective along the line to a better point was not even monotone.
* **"Converged" is a stop, not an optimum**: restart the optimizer from its own final point (here one iteration, 16 evaluations, no change) and compare the objective with the other routes' on the SAME footing. `compare_fits` puts the joint-sigma direct route and the profiled engine route on one scale in its "vs PEtab's" column (the NLLs themselves differ by the profile constant, 156.5); to compare by hand, re-score the direct route's parameters with `score(problem, params_without_sd, bounded=False)`.
* **The published parameters need not be optimal**: here the sigmas are free and every route that progresses ends 400 to 700 below them; and **a start can fall into a plateau where the model produces nothing** (the epidemic never takes off: every observable about 0, NLL +589 for the direct route and +484 for PyAntiGen): both routes and Nelder-Mead had one. Report all five starts.

## 24. Pitfalls found on Fujita_SciSignal2010 (declared sigmas, Levenberg-Marquardt, plateaus, a simulations.tsv at other parameters)

* **A condition's driving rule can be a constant on the measured window**: `EGF := piecewise(EGF_rate * time + EGF_0, time <= EGF_end, 0)` with `EGF_rate` = 0 and `EGF_end` = the last measurement time is the parameter `EGF` = `EGF_0`, set per experiment in `Update_parameters` (AMICI treats it as fixed). Check the facts in a test (rate 0, end = last time) and leave out the conditions without data (pulses, ramps), saying so.
* **A number inside a rate law is a parameter** (`68190` in the synthesis rate: `EGFR_basal`, value in the parameters file), and the test asserts the SBML's rate law contains it.
* **A declared sigma per point is a data column** (`sigma_<observable>` beside each measurement, `noise_column`): 18 blocks of declared sigmas (`... + 0 estimated sigma(s)`), no profiling. **Then Levenberg-Marquardt is a route**, and here the best one.
* **The benchmark's `simulations.tsv` can disagree with the nominal parameters** (here by a median 0.35 % and up to 39 %; at the SBML's own values it is worse): align it by row order (its condition ids are `model1_dataN`, its observable ids are PEtab's) and, when two independent implementations (RoadRunner reference, PyAntiGen/AMICI) agree with each other, do not adjust anything; say it. Do not spend time looking for a bug in your module first.
* **A jump of the reference's own rule at its last time** (`time <= EGF_end` with `EGF_end` = the last measurement) makes the reference differ from a constant-EGF model by 2e-6 at that time: allow it in the test tolerance and say why. (`reference.simulate_petab` stops short of time-valued condition parameters strictly inside the window only.)
* **L-BFGS-B can stop on a plateau where the model is dead**: NLL 9,879.17 is `sum 0.5 (y / sigma)^2 + sum ln sigma` of a model that is 0 everywhere (compute it from the data file: it names the plateau), and two independent routes (PyAntiGen's and the direct PEtab-to-AMICI) stopped at the same value to four decimals. **Two routes stalling at the same objective means a plateau of the problem**, not a bug of either; confirm by the gradient (the AMICI gradient is 0 there and finite differences at h = 1e-3 are 0). Levenberg-Marquardt left all of those starts.
* **"line search failed" near the optimum**: PyAntiGen's L-BFGS-B takes f from RoadRunner and g from AMICI, which differ by ~2e-6 in the objective, and stops when the decrease is of that size; the direct route (f and g both AMICI) went 0.1 further. With declared sigmas use LM; otherwise read the objective, not the message.
* **A finite-difference gradient needs a scan of the step**: at h = 1e-6 decade the reference's own noise gave 0.39 for a component whose analytic value is 0.347; at h = 1e-4 it gave 0.348. Scan h = 1e-3 ... 1e-7 before blaming AMICI (section 23 was the opposite: too large a step).
* **Replicates that differ only in a parameter** (`EGF`) each compile their own AMICI model (6 compiles, about 2 minutes) unless `share_models` is set in `analytic_gradient`: set it when the replicates' outputs and events are the same.

## 25. Pitfalls found on Fiedler_BMCSystBiol2016 (closed-form initial states, a clock inside a rule, a sigma that is two estimated parameters multiplied)

* **Closed-form initial assignments are a steady state: do not copy them, pre-equilibrate.** Six expressions of the parameters (100 kB) are the fixed point of the cascade without inhibitors. Check that claim numerically first (integrate the model without the inhibitors and with the clock frozen: here it matched to 1e-15 after 100 hours), then start the species at their conserved totals (`RAF_total` ...), run an untracked block, and switch the condition's inhibitor on by an event at its end: the closed form reads no inhibitor, so PEtab's SBML switches it on at t = 0 over the uninhibited state. A test of the equality at random parameters (not only the nominal) is the safeguard: it fails where the pre-equilibration is too short.
* **A rule of `time` that starts with the experiment** (`k1max := k10 - k11 * exp(-t/tau2) * (exp(-t/tau1) - 1)`) needs the clock to start after the pre-equilibration: `clock := piecewise(0, time < t_start, time - t_start)` with `t_start` a parameter equal to the pre-equilibration's length; keep the parameter and the solver's constant equal in a test.
* **A replicate with no events must say `no_inputs`** even when a rule depends on time: the engine's AMICI route otherwise stops at setup ("the replicate has no schedule and no events to read one from"). The time-dependent rule is in the compiled model, not an input.
* **A noise formula of two placeholders** (`noiseParameter1_x*noiseParameter2_x`, both estimated, one of them also the observable's scale) is not a profiled noise parameter: `compare_fits.signal_noise` counts it as a formula of fitted parameters and scores PEtab's full likelihood; the model has `noise_<observable> := scale * sigma` as a rule and `noise_variable` reads it. (Isensee was the product of three parameters in the formula itself, Laske a constant times one placeholder.)
* **AMICI refuses timepoint-specific observable or noise parameters** ("Please flatten the problem"): `petab.flatten_timepoint_specific_output_overrides(problem)` before the import. The importer's output directory after a failed import is not empty and blocks the next one.
* **Several gels, one readout: observables per series.** Each series (observable parameter) is its own column of the model and of the data file, with its own noise rule; the plot has one panel per series or the data of the other series look wrong by the ratio of the scales.
* **A perturbed start can fail a few decades away**: RoadRunner stops at the end of the pre-equilibration with "too much work" for extreme line-search points (the engine scores 1e10 and the line search backs off); the AMICI route is unaffected. Check the start itself first (here it simulates fine), and do not mistake a slow fit for a stuck one: count the progress saves.
* **A start that ends on the boundary** (three parameters on their bounds, a gradient that points out) is a constrained local optimum, +30 here: two independent routes agreeing on it, and the gradient equal to finite differences, say it is not a bug of either.

## 26. Pitfalls found on Elowitz_Nature2000 (a reaction that looks like a typo, a tiny fitted state, a direct route that died at a trial point)

* **A reaction of the SBML that looks like a mistake is the benchmark's model**: the sixteenth makes GFP instead of GFP_mRNA (GFP_mRNA is then never made). Copy it, say so in the module's docstring and in a test (the reaction's products, and "nothing makes GFP_mRNA"), and let the rate test cover all sixteen laws; do not fix it.
* **A hard-coded number is a parameter, even a unit conversion** (`60` = seconds per time unit in every transcription rate): `t_unit` in the parameters file.
* **A tiny state that is a fitted initial amount** (GFP starts at 3e-5): AMICI needs absolute tolerances far below it (rtol 1e-10, atol 1e-14, a retry ladder as tight), as for Giordano; the gradient at a perturbed start then equals finite differences to 1e-7.
* **A start clipped into the bounds scores a hair better than PEtab's published point** (-0.0003 here: `KM` is 1.0001e-5 against the bound 1e-5). Read "vs PEtab's" with that in mind for seed 0.
* **AMICI can fail to take its first step at a trial point** ("CVODE ... At t = 0 and h = 6.6e-20, the corrector convergence test failed", status -9 or -1) at every tolerance of a retry ladder. PyAntiGen's engine scores such a point 1e10 and the line search backs off; `amici_direct.py` raised and the fit died (all five perturbed runs here, a Lang run earlier). It now has `--fail-value` (default 1e10, zero gradient); the count of failed evaluations is in its RESULT line.
* **When the published point is the optimum, every route that works ends at it** (here within 0.007, parameters within 0.04 decade at the median): a poorly determined parameter can still move 0.3 decade without changing the objective. Nelder-Mead's 3.9-decade excursion with an NLL 0.017 worse is the same flatness, not another optimum.
* **A one-condition, one-observable problem has nothing to compress**: the module's docstring outweighs the SBML's information; say so in the size comparison.

## 27. Pitfalls found on Crauste_CellSystems2017 (a knife-edge model, a tolerance-sensitive one, a route that reaches the optimum and is discarded)

* **Check what the solution does when the integrator tolerance changes** before trusting a match to the reference: here the PyAntiGen engine's default 1e-10 gave counts 4e-4 off PEtab's (which integrates tighter) while the likelihood differed in the sixth digit. Compare RoadRunner at 1e-6, 1e-10 and 1e-13 against the benchmark's `simulations.tsv`; the tolerance that matches it goes into `Solver_settings` (abs 1e-16, rel 1e-13 here).
* **A model that blows up in finite time** (P' = rho_P P^2 unless cleared) makes the reference raise CV_CONV_FAILURE for most perturbations. The random-parameter test of `compare` cannot use 10^U(-0.3, 0.3): probe which one-parameter moves the reference survives (a ten-line loop over `simulate_petab`) and move every parameter in the safe direction; document the direction in the test.
* **Perturbed starts can be un-integrable**: seeds 1 and 3 here. PyAntiGen's L-BFGS-B and LM stop with "no evaluable start", the direct route scores the start at the wall and stops after one evaluation (zero gradient: it reports "converged"), and RoadRunner's Nelder-Mead can spend tens of minutes in CVODE on them. Give Nelder-Mead only the starts that evaluate (`run_all_fits.sh`), and say in the results that the others cannot be run.
* **A line search can stop at the wall**: from a start that evaluates, L-BFGS-B tried a point where the infection blows up (1e10) and ended 10 nats above the optimum while Nelder-Mead from the same start reached +0.03. Report it as the route's result, not as a different optimum.
* **LM can reach the optimum and still be discarded**: "not converged: no model decrease available (pred 1e-14)" at f = 171.666268, the published optimum, raises in the engine and nothing is cached, so the comparison table has no LM row. Read the `[lm fit]` lines of the log for the number, and put them in the results; the strict gradient certificate is not met at a point with parameters on their bounds (mu_LE at 1e-10).
* **A background launch that `set -e`s on the first failed fit loses the rest**: every fit line of `run_all_fits.sh` ends in `|| true`.
* **Nothing to loop over is nothing to compress**: 12 reactions written one by one; the definition is 3.2x larger than Tellurium's clean Antimony and the whole project 1.1x larger than PEtab's tables. Say so in the size comparison.

## 28. Pitfalls found on Chen_MSB2009 (a 500-species rule-generated network, a ramp RoadRunner cannot cross, 130 s a gradient)

* **A rule-generated network is a table of rate-constant pairs.** Parse every law (`cyt * (kf * R1 * R2 - kr * P)`), group the reactions by (forward factors, backward constant) and write one line per group (`kf | kr : A+B>C ...`): 827 reactions are 107 groups, 18 kB for a 1 MB SBML. Prove the table with a test that rebuilds the multiset of (kf, kr, sorted reactants, product) from the SBML and compares it with the module's (a stoichiometry of 2 is a `^2` in the law); the generator asserts the pattern holds for every reaction (the 6 pure-reverse ones, `-c * k`, are a group with forward factor `0`).
* **An input that switches on with a short ramp** (`A * piecewise(0, time - 1800 < 0, 1) + sin(50 * pi * (time - 1799.99)) * (...)`, a quarter sine over 0.01 s) **can hang RoadRunner at tight tolerances**: CVODE does not return (the PEtab reference died with CV_TOO_MUCH_WORK; a one-step probe at 1799.99 + 1e-8 never returned). AMICI makes the breakpoints events and integrates it at once. Look for it first with a RoadRunner probe stepping to the breakpoint with a timeout. `reference.py` crosses a window of 1 ms before to 20 ms after the ramp at rtol 1e-4 (windows from the `time - T` numbers of the rules, breakpoints less than 1 s apart): AMICI and the windowed RoadRunner agree to 1e-7 afterwards. Write the ramp once (`smooth_step(A, T)`) and test the module's text against the SBML's through libsbml.
* **The benchmark's `simulations.tsv` need not be what two solvers agree on**: here both differ from the table by 2.8e-3. Compare the reference with AMICI's PEtab importer first; give the test the tolerance the table allows and say why.
* **When RoadRunner cannot integrate the model, no engine path that uses it works**: `--simulate --backend amici` does; `--optimize --no-fit` (evaluate_x0) hangs; an L-BFGS-B fit's objective went through RoadRunner's `safe_simulate` retries (~1,000 s an evaluation); LM is AMICI throughout. Take the engine's value at the start from the first `f` line of an LM run and compare it with the reference. Put `share_models: True` in the gradient settings when conditions differ only in parameter values (one compile instead of one per condition).
* **A gradient of 500 states and 155 parameters costs ~130 s** and nothing in the engine speeds it up (no sparse solver or thread option; the direct route with KLU is 5x faster than AMICI's dense default, 139 s against 655 s; looser sensitivity tolerances change nothing). Budget it: run the routes side by side (24 cores, ~1 GB each), `PROFILE_WALL_TIME=4h` for the engine's fits, `--max-evals` and `--wall` for `amici_direct.py`. Parameter vectors a few decades off integrate in minutes or hours: a single call can swallow the budget (two direct runs sat in one call for 90 minutes).
* **A process that does not return loses its fit**: the engine's LM fits did not return for over an hour after "INCOMPLETE: this run reached its stop time", L-BFGS-B only checks the deadline between iterations, and `amici_direct.py` (before `--wall`) wrote its result only at the end. The engine's progress snapshots (`results/<Model>/<Model>_<experiment>_optimization_progress_<run start>.json`, the best point so far, one file per run named by its start second) are how the results were recovered (`recover_fits.py`). Write partial results from the start next time, and do not reuse a log file name: the re-run overwrote the first run's progress lines.
* **When RoadRunner cannot integrate the fitted vectors either, score them with AMICI**: `score_amici.py` writes `scores_amici.json` (NLL in `compare_fits.score`'s convention: -logL - N/2 ln 2 pi for declared sigmas) and `curves/<label>.csv`; `compare_fits.py` and `plot_fits.py` use them when the file exists.
* **Bounds that are a rule of the nominal value** (lower = 1e-5, or a tenth of the nominal value when that is below 1e-5; upper 1000) are written as the rule and a test compares the 155 bounds with the table's.
* **A published nominal point is not necessarily near the optimum** (NLL 130481 here, fits at 1e3 to 1e4 within hours): report fits against the best found and say that none converged.

## 29. Pitfalls found on Bruno_JExpBot2016 (conditions that name estimated parameters, different observables in different conditions, a tiny model)

* **A conditions table whose cells are numbers OR names of estimated parameters** (`init_bcar1`, `szea` in a multiplier column): keep it as text in `data/<Model>_conditions.csv` (`dtype=str`), set the numbers in `Update_parameters`, and set the names in `Update_opt_parameters` from `parameters.get(name, r[name])`. The estimated names (`init_bcar1`, ...) are plain rows of `_parameters.csv` that no rule reads. The AMICI gradient reaches them through the engine's replay of the hook: check it against finite differences (here 9e-8 of the largest component, with six fitted initial amounts and `szea`).
* **An initial amount a condition sets** (`init_bcar` = `init_bcar1` in one condition, `init_bcar2` in another, 0 elsewhere): the model parameter `init_<species>` is read by an initial assignment in `_InitialConditions.csv`, and the hook sets the parameter AND the species `<species>_<Comp>` (the engine resets, runs `Update_parameters`, then the fitted values; RoadRunner reads the assignment at load). `share_models: True` lets the six conditions use one AMICI model.
* **`emit` handles one condition only** (`write_wide_data_csv needs exactly one condition pair`) and writes the SBML's values for parameters every condition overrides (`init_bcar = 3.26`): a small script (`benchmarks/<Model>/make_data.py`) writes the parameters, initial conditions, conditions and a wide data file with a `condition` column (as for Fujita).
* **Conditions measure different observables**: an observable with no value in a condition must not appear in that condition's `loss_config` (a block with no points), so `Loss_config` reads the data file (cached with `lru_cache`) and lists the observables that have values. An observable with no measurement anywhere (`obio`) is left out of the model; the test says so.
* **`nohup ... &` inside `wsl -- bash -lc` does not survive the call**: the benchmark died with the shell. Run `wsl -d ubuntu-amici -- bash -lc "bash run_all_fits.sh"` itself as the background command.
* **A tiny problem fits in seconds and every AMICI route agrees**: compare the parameters (median shift 0.000 decade), not only the objective. Nelder-Mead can still stall from a start (+12.9 here); keep it in the table as a result.
* **Nothing to loop over is nothing to compress**: six reactions and six conditions; the definition is 4.3x larger than Tellurium's clean Antimony in code lines and the project 1.1x larger than PEtab. Say so in the size comparison.

## 30. Pitfalls found on Brannmark_JBC2010 (a pre-equilibration, an input that is a rule of time, one noise parameter per data series)

* **An input that is `piecewise(0, time - t_k < 0, 1)` times a dose, for two steps** (conditions give `insulin_time_k` and `insulin_dose_k`): the model's rule is the sum of two LEVEL parameters (`insulin := insulin_level_1 + insulin_level_2`, both 0 at the start), and each step is an event `at (time >= T_PREEQUIL + t_k): insulin_level_k = dose_k` generated per replicate (`Events.doses`); a dose of 0 is no event, and a condition with none says `no_inputs: True`. The pre-equilibration is the untracked block with the data times shifted (as for Isensee).
* **Check the pre-equilibration length at the slowest parameter**, not at the nominal one: `compare` with the slowest rate constant at its lower bound (`k1aBasic = 1e-6`) against the reference's steady state; here 1e6 minutes agrees to 2e-8. Put that case in the test.
* **One observable with a different scale in each experiment** (`observableParameter1_IRS1_P` = `k_IRSiP_1Step` or `k_IRSiP_2Step`): one rule per data series, named after the observable and the series; the data file has a column per series and `compare(column_of=...)` maps a PEtab row to it by (observableId, observableParameters). One PEtab condition (`Dose_100`) can serve two experiments: it is one replicate with three series.
* **One estimated noise parameter per series, one of them shared by seven conditions with a single point each**: `sigma_pool` per series (in `Loss_config`) and ONE constant `sigma_block` on every loss element (in `Optimizer_settings`). The engine's line `4 block(s), 43 points, k=18 parameters + 4 estimated sigma(s) = 22` is the check, and the profiled sigmas at the nominal point equal PEtab's. No Levenberg-Marquardt (it needs declared sigmas).
* **The data loader drops series a condition does not measure** (`dropna(axis=1)`): plots and anything else that indexes `data[series]` must test `series in data`; `Loss_config.measured` reads the CSV itself.
* **`plot_fits.py` mixed footings in the legend** when some fits carry their sigmas (the direct route estimates them jointly: its NLL has `N_est/2` more) and others profile them: the published point showed +102.4 beside +80.9 for fits that were no worse. It now puts every NLL on the profiled footing, as `compare_fits` does per fit. Read the "vs PEtab's" column of the comparison, not the raw NLL column, when routes differ in how they treat sigma.
* **Shell heredocs with apostrophes inside break the Bash tool** (an unterminated-quote error and nothing written): write Python and test files with the Write tool, and `rm` a file you copied before overwriting it (Write needs a Read first).
* **Nothing to loop over is nothing to compress** (11 reactions, 8 conditions): the definition is 3.2x larger than Tellurium's clean Antimony in code lines and the project 1.03x larger than PEtab. Say so in the size comparison.

## 31. Pitfalls found on Borghans_BiophysChem1997 (a tolerance-sensitive oscillator, a published point that is not the optimum, an AMICI call that never returned)

* **A tolerance-sensitive oscillator**: compare the engine with the reference at the nominal point first (`compare`): 1.8e-6 relative at the engine's default 1e-10, 5e-12 at rtol 1e-12 / atol 1e-14 (put them in `Solver_settings`; the same lesson as Crauste). The benchmark's own `simulations.tsv` is 4e-5 off the reference: that table was made at a looser tolerance.
* **A finite-difference check of an AMICI gradient needs a step sweep on an oscillator**: with the 1e-4 decade step of the other problems the "gradient error" was 37% (K_par -23422 against -31352); at 1e-6 it was 6e-5, and the AMICI gradient was identical at rtol 1e-8 and 1e-12. Try two steps before suspecting the gradient (`H` in the scratch `borg_fd.py`).
* **The published point is not necessarily the optimum**: from it both L-BFGS-B routes gained 26 to 28 NLL (the table's "vs PEtab's" column says -26 to -28, i.e. better). Report the best value seen as the reference for the perturbed starts, not only the published score. A small move (0.12 decade at most) was enough: an oscillator's phase.
* **Perturbed starts of an oscillator end in different local optima** (21 to 32 above the published point from all five, Nelder-Mead included, none converged): report them as results, with the parameter distances, and say that the multi-start does not find the optimum.
* **An AMICI call can hang at a corner of the parameter box** (forward sensitivities Inf at t = 0.0795, millions of warnings, 28 minutes in one call, a 1.3 GB log): `--max-evals` cannot stop it. Put a `timeout` on every fit of `run_all_fits.sh`, kill a hung one with `pkill -f 'label <x>_seed[N]'` (the bracket keeps the pattern from matching the shell), say in the README that the route has no result for that start, and strip the warning from the log (`grep -v`, keep the count).
* **Initial amounts as estimated parameters on a linear scale in (0, 1)**: a perturbed start x 10^U can leave the box (clip to the bounds, as `fit_problem` does; the scratch gradient scripts need it too); `parameter_scale` is a dict (`lin` for these three, `log10` for the rest).
* **A log10 observable's engine NLL equals `compare_fits.score`'s**: the Jacobian of the log is in neither (`profile_const` aside), so the objective test needs no correction.

## 32. Pitfalls found on Boehm_JProteomeRes2014 (compartment volumes that are not 1, an initial assignment of a fixed parameter, a rule of time)

* **Compartments of volume 1.4 and 0.45**: species are amounts; a custom rate law carries the volume (`V_Cyt * k * S` where S is a concentration: the generator writes `(S / V)` for a species in the law), a rule that reads a species divides by the volume itself (`pApB_Cyt / V_Cyt`), and the initial amount is the concentration times the volume. `emit` writes the SBML's `initialConcentration` (1) times the volume (1.4) for a species that has an initial assignment: **always compare `emit`'s InitialConditions with the SBML's initial assignments** (`sbmlToAntimony` shows `STAT5A = 207.6*ratio`) and write the expression (`STAT5_total * ratio * V_Cyt`, with the 207.6 as a parameter) in `make_data.py`.
* **A test of derivatives needs the right RoadRunner semantics**: `ref["S"]` sets the AMOUNT of a species, `ref["[S]"]` its concentration, and `getRatesOfChange()` is the rate of the amount. With ref set by `ref[s] = conc` the SBML side held an amount of `conc` and the two derivatives differed by exactly the ratio of the volumes (1.4 / 0.45): that looked like a wrong rate law and was the test. Set `ref[f"[{s}]"] = conc`, `mine[s_Comp] = conc * V`, and compare the rates directly.
* **Parameters PEtab fixes** (`ratio`, `specC17`, estimate = 0): they are in `_parameters.csv` at their PEtab values and not in `BOUNDS`; `compare(..., parameters)` with a perturbed `ratio` is ignored by the engine and differs from the reference by up to 40%. Perturb only the estimated parameters in the test (the failure looks like a conversion bug).
* **Stoichiometry 2** is a repeated species in the reactant or product list (`[A, A]`), and the derivative test covers it (the export of a homodimer makes two molecules).
* **A rule of time without events** (`Epo := Epo_0 * exp(-k * time)`): `no_inputs: True` on the replicate (as for Fiedler), and the Epo amplitude is a parameter (`Epo_0`).
* **An unidentified parameter shows as 0 gradient and a spread across routes** (`k_imp_homo`, 1e5-ish): five parameters agree to three digits in all 17 fits and this one moves 0.27 decade at the same NLL. Say which parameter is loose, not just "0 of 6 more than 0.1 decade".
* **Everything converges on a well-posed small problem**: 17 of 17 fits reach the published NLL (PyAntiGen's L-BFGS-B, the direct route and Nelder-Mead alike), unlike the oscillator (Borghans, 31) or the large network (Chen, 28): report it as the baseline the others are read against.

## 33. Pitfalls found on Blasi_CellSystems2016 (measurements at time = inf, a network generated from state names, one shared sigma over many observables)

* **A measurement at `time = inf` is a steady state**, which the tool did not support: `simulate_petab` tried to integrate to infinity (CVODE "h = inf"). It now brings the model to its steady state (the Newton / integration machinery of the pre-equilibration, with the condition applied) for the `inf` rows of a (pre-equilibration, condition) block, and the finite rows are simulated as before. `verify.compare` reads the project's LAST output for such a row (its time offset is otherwise `inf - inf`), and `plot_fits.py` draws the scatter figure (model against measurement) when every time is inf (the time-course path divided by a zero span). In the project: simulate to a long `T_STEADY` with the data rows at that time, and check the state against the reference's steady state at the nominal point AND with the slowest rate far below it (`a_basal` / 1e4 here).
* **`simulations.tsv` of a steady-state problem has one value per observable** (288 rows = 16 observables x 18 replicates, all the same per observable, one observable with no measurement): compare per observable (`groupby("observableId").first()`), not row by row.
* **A network of states named by their sites is generated, not written**: `states()` (subsets of the four lysines, named in the SBML's order) and `edges()` (add one lysine) give the 32 reactions; the SBML's 25 assignment rules `a_x := a_basal` become one default (`SPECIAL` holds the seven exceptions). A test resolves the SBML's rule chain and compares the 32 (source, target, rate) triples with the module's: the generator and the SBML cannot drift apart silently.
* **An Antimony id cannot start with a digit** (`0ac_to_k5`): prefix the reaction name (`acetylate_...`); the generator said "no errors" and the failure would have come later.
* **Replicates at one time and one shared sigma**: 18 rows with the same time, a column per observable, blank in the rows beyond the 12th for the three observables with 12; `sigma_pool` the same on every observable gives one profiled sigma for 252 points (`1 block(s), 252 points`). The parameter table's `sigma` (0.1) is a starting value, not the ML sigma (0.253): the reference's score and the engine both profile it.
* **A well-posed fit shows as 0 of 8 parameters moved and every route within 1e-3 of the published NLL**: 17 of 17 fits agree (the published point is slightly off the optimum because its values are rounded). It is the baseline the harder problems (Borghans, Chen) are read against.

## 34. Pitfalls found on Bertozzi_PNAS2020 (a noise formula that is an estimated parameter, observable ids that AMICI renames, a model too small to compress)

* **`noiseFormula = sd_I_CA` and no `noiseParameters` column**: the noise parameter is read from the observable table. The engine profiles it (one block per condition and observable); `compare_fits.score` and `amici_direct.py` already know the form (`_formula_noise`). The direct route broke in its start-value code anyway: AMICI's importer FLATTENS observables that differ by condition (`y_I_CA` becomes `y_I_CA__u_CA` in `prob.observable_df`), so the map from observable to noise parameter did not match the reference's plain ids and a noise group had no rows (`ZeroDivisionError`). `_noise_rows` now looks up both spellings. A route with a crash like this silently drops out of the benchmark: check that the number of fits per route is what the script promises.
* **The first launch of a Linux fit that fails with SWIG ("SwigPyObject has no attribute module") leaves a compiled model in the output directory, and the next launch reuses it**: with `/opt/venv/bin` first on `PATH` it still fails. Use a fresh `AMICI_OUT` (wsl `rm -rf` is blocked) and launch through a script file: `$SEED` in a long `wsl -d ... bash -lc "..."` string was expanded to nothing by the outer shell.
* **A derived constant with an initial assignment** (`beta_N = R0_ * gamma_ / N_`) is a RULE in the model (AMICI differentiates it), but in the SBML RoadRunner evaluates it once at load: a derivative test that changes `R0_`, `gamma_` and `N_` must set `ref["beta_N"]` by hand (the rates were off by 1e7 otherwise: that looked like a wrong rate law).
* **libsbml writes a one-factor product** (`<times> I0_ </times>`) as `times(I0_)`: compare initial assignments after normalising, or with the string as written.
* **Conditions that name estimated parameters and a species that starts from two of them** (`S = N_ - I0_`): the hook sets the parameters and BOTH species; `N_` is a number of the condition, `I0_` a name. The AMICI gradient (5e-7 against finite differences) shows that the replay reaches them.
* **A model too small to compress**: the definition is 1.5x larger than PEtab's, 9.5x larger than clean Antimony, the estimation problem 5x larger and everything 2.7x larger. `compression.py`'s sentences said "smaller" and divided the wrong way round for a project that is larger; the Bertozzi copy chooses the word and the ratio (a problem whose project is larger should say so: check the generated COMPRESSION.md for "0.7x smaller").
* **A well-identified growth rate but poorly identified R0, gamma and I0**: 17 of 17 fits end within 0.0034 NLL of the published point with parameters up to 0.36 decade apart; say so in the results, with the reason (ten days of near-exponential growth).

## 35. Pitfalls found on Beer_MolBioSystems2014 (a lag time that is fitted, rates written as source reactions, 19 conditions that name six parameters each, a long and expensive fit)

* **A reaction with no reactant and one product is a rate of change** (the SBML's way of writing `d species / dt = f(...)`): the module uses a custom rate per species (`V_Medium * (...)`, the compartment volume being 1 but present) and the derivative test compares `getRatesOfChange()` of both models. Check that each reaction has no reactant before relying on it (the test asserts it).
* **A switch at a fitted time** (`lag := piecewise(0, time - tau < 0, 1)`, `tau` among the 19 x 6 names the conditions use): the hook sets `tau` per replicate from the fitted value, replicates use `no_inputs: True`, and AMICI differentiates through the piecewise rule: the gradient test (3.7e-6 of the largest component against central differences of the reference) is what tells you that it works. The derivative test checks `tau = 0` (on) and `tau = 100` (off).
* **Nominal values are zero at the start, so a relative comparison is meaningless**: the culture and the reporter start at 0 (and the reporter stays near 0 for hundreds of minutes). Compare ABSOLUTE differences (`max_abs < 1e-7`) and the log-likelihood relatively.
* **Conditions that name six estimated parameters each**: 19 rows of six NAMES (`Bacmax_<experiment>`, `ksyn_<strain>`...) and the parameters shared across the experiments of a strain. `make_data.py` writes the six model parameters at the first condition's nominal values and EVERY estimated name as a parameter; the hooks overwrite per replicate. The test checks that the names follow the patterns (strain for ksyn/kdim/kdegi, condition for Bacmax/beta/tau).
* **Budget before you launch**: the first launch (6 seeds, 400 evaluations, Nelder-Mead 2000) would have taken more than 10 hours at 7 s (PyAntiGen) and 16 s (direct route) per evaluation; measure the speed on 5 evaluations first, then size `SEEDS`, `MAX_EVALS` and `FIT_TIMEOUT`. The run script now reads them from the environment (defaults: seeds 0 1 2, 200 evaluations, 7200 s).
* **The published point is not the optimum, and the budget is not the optimum either**: all six L-BFGS-B fits end 77 to 182 NLL below the published point and are still decreasing; say "budget", report both routes next to each other and note that parameters moved by up to 1.5 decade.
* **Nelder-Mead at 70 parameters is useless** (300 evaluations, 50,000 NLL above the start's neighbourhood); keep it as the cheap RoadRunner baseline but do not call it a competing route.
* **The direct route's joint-footing NLL differs from the profiled one by N_est/2** (13,566 here); `compare_fits` already subtracts it in "vs PEtab's"; the "NLL (PEtab reference)" column of the table shows the route's own footing.
* **Compression**: a 4-rate model plus 19 conditions is not small enough to hide the Antimony overhead (definition 1.2x larger than SBML + conditions, 14x larger than clean Antimony) but the data file (13,566 rows, two observables as columns) is 3.5x smaller than PEtab's measurements table, so the project is 3.4x smaller overall.

## 36. Pitfalls found on Bachmann_MSB2011 (48 readout series, noise that is partly profiled and partly a formula, a stiff model, a published point that is the optimum)

* **A scaled readout per series is one rule per series, not one rule per observable.** 20 PEtab observables with `observableParameters = offset_X_<series>;scale_X_<series>` are 48 rules `observable_<obs>_<series>` (the series is what follows `scale_<readout>_`); an observable with a literal `0` offset (`0;scale_pSTAT5_dr10`) has no offset term. Write the series table in the module (a loop per observable), the data file long (`condition,time,observable,measurement`) with the log10 of every log10 observable, and map a measurement row to its series in `compare(column_of=...)` and in `make_data.py` from the same rule. Check that the set of data series equals the set of rules.
* **Replicates at one time** (42 groups of up to 4): the loader numbers them (`cumcount`) and pivots on (time, k); match PEtab rows to data rows the same way in the test.
* **Noise that is partly profiled and partly a formula.** `noiseFormula = noiseParameter1 + noiseParameter2` (one noise parameter plus a second one that is 0 or `sd_pSTAT5_socs3oe`) makes `signal_noise` true, and the old score then used PEtab's full likelihood at nominal noise for EVERY route: a profiled fit scored against the wrong sigmas. `compare_fits.profiled_noise` finds the noise parameters that are the whole noise of their rows and that no formula uses (here 10 of 12) and `_score_mixed` profiles those and evaluates the rest at the fit's parameters; the parameter used in a formula (`sd_STAT5_au`, which is also the whole noise of the `tSTAT5` series) must make EVERY row that uses it declared. `profiled_noise` is empty for Fiedler, Isensee, Lang, Liu and Raia, whose scores did not change. In the project the declared series use the model's rule `noise_<series>` (`noise_variable`, listed in `Observed_species`: the column is `noise_<series>`, not the series) and the pooled ones `sigma_pool`; the engine prints `19 block(s) ... (9 zero-cost sigma(s))`.
* **A noise term that only one condition has** (`sd_pSTAT5_socs3oe`, in `model1_data12`): when a condition flag already says which condition it is (`SOCS3oe` = 1 there), write the rule with the flag (`sd_STAT5_au + SOCS3oe * sd_pSTAT5_socs3oe`) instead of making a series per condition.
* **Stiff models need the solver tolerance of the reference**: with the engine's 1e-10 the 541 values were 4.7e-7 away (log10 scale) from the reference at 1e-14 / 1e-12, and 6.5e-13 once the project asked for the same. Check an unexpected 1e-7 against the tolerance before looking for a wrong rate (as for Borghans, 31).
* **Species with initial concentrations that are expressions of fitted parameters and of condition numbers** (`SHP1 = init_SHP1 * (init_SHP1_multiplier * SHP1ProOE + 1)`): as in Lucarelli and Beer, an expression in `_InitialConditions.csv` for AMICI and the species set in BOTH hooks for RoadRunner; the AMICI gradient (4.4e-8 against finite differences, over all 103 parameters) confirms it.
* **The reference's `simulations.tsv` is 2.4e-5 off** (relative; looser solver): compare with a tolerance of 1e-4 and align the rows by (observable, condition, time, observable parameters, k-th occurrence), not by position (the file's row order differs: a positional comparison shows differences up to 79).
* **Get the number of SBML global parameters right before asserting it** (37 = 29 + the 8 a condition sets; the first guess in the derivative test was 40).
* **A published point can be the optimum**: PyAntiGen's L-BFGS-B stopped after 3 evaluations at the published point (relative reduction below the tolerance), and the perturbed starts all return to NLL -949.79 within 0.012 with 3 of 103 parameters 0.1 to 0.28 decade away. Contrast with Beer (35), where all fits ended 77 to 182 below the published value. Report the published point's status for each problem, not a general rule.
* **Nelder-Mead cannot move 103 parameters** (+200 and +212 after 1,500 evaluations): keep it as the cheap RoadRunner baseline.
* **Missing PEtab visualization file**: `compression.py` must accept a problem without one (zero size, ratio "none").
* **Compression**: 36 reactions of mass-action-like rates and 48 series rules are 2.1x smaller than the SBML in bytes, 1.4x larger after gzip, 3.6x larger than Tellurium's clean Antimony; the long data file is 1.6x smaller than the measurement table.

## 37. Pitfalls found on Armistead_CellDeathDis2024 (a noise proportional to the signal, an objective that explodes, a published point on the bounds)

* **`noiseFormula = noiseParameter1_X * X` with the four `sd_X` estimated is signal-dependent noise, not a profiled sigma**: the same treatment as Raia (13): a rule `noise_X := sd_X * X` in the model, `noise_variable` in the loss, the `sd` among the fitted parameters, the score PEtab's full likelihood (`signal_noise`; `profiled_noise` is empty here). Check the engine line: `8 block(s), 58 points, k=14 parameters + 0 estimated sigma(s) = 14 (8 zero-cost sigma(s))`.
* **An objective that is 1e16 in parts of the box ends a gradient fit early.** With sigma proportional to the simulated signal, a parameter vector that makes a species tiny gives residual / sigma of 1e8: the engine scores an objective at or above 1e10 as a failed evaluation with a zero gradient, and L-BFGS-B then stops at the last good point (PyAntiGen seed 5: +81.9 after 14 evaluations, "converged"). The direct route (no failure value) and Nelder-Mead do not stop there. When a fit "converges" after a handful of evaluations at a poor NLL, look for the `[opt] WARNING: the objective is ... failure value` line before calling it a local optimum.
* **A published point on the bounds** (`k0` and `k2` at 1000, `k3` and `k5` at 0.001, `alpha_hai1a` at 0.5000000539): clip the start into the box (seed 0 is the nominal point clipped), and expect 3 evaluations from it. A local optimum with another parameter on a bound (`k1` = 0.001, NLL -353.317) is reached by two independent routes: not a bug of either.
* **Two time points do not constrain the dynamics**: the fits that agree in NLL to 0.2 have a ceramide peak anywhere from 1.1 to 2.0 and a sphingosine peak 60 times apart; say so next to the table (`fits.png` shows it).
* **Linear parameters beside log10 ones** (`alpha_hai1a`, `alpha_cer`): `parameter_scale` as a dict; the gradient test needs the linear parameters' derivative with respect to their own value (no `p ln 10`).
* **Conditions that are numbers need no hook beyond `Update_parameters`**: the species are set there (RoadRunner) and `init_<species> * V` is in `_InitialConditions.csv` (AMICI). No `Update_opt_parameters` is needed when nothing fitted feeds an initial amount.
* **A tiny linear model is a good check of the whole pipeline**: 8 reactions, 14 parameters, 17 fits in under a minute each; the three routes disagree here although each agrees with the reference, so the spread is the problem's, not the conversion's.
* **Compression**: 2.9x smaller than the SBML in bytes, 3.5x larger than clean Antimony, and the estimation problem is larger than PEtab's tables (1.45x): the saving is in the definition, not in a small estimation problem.

## 38. Pitfalls found on Alkan_SciSignal2018 (73 conditions, a model that repeats itself, declared sigmas, AMICI cost)

* **A network that appears twice (S and G2 phase) is written once**: the module loops over the phases and the proteins; the SBML's rate laws are copied as text and `conc()` replaces every species name by `<species>_Well / V_Well` (regex with word boundaries over the species list: `init_Cells` does not contain `Cells`). The derivative test against the SBML at random states, with the fixed `init_*` fractions varied too, is what proves a loop equals 96 hand-copied reactions.
* **`piecewise(1, SN38_level > 0, 0, SN38_level <= 0)` of a condition value** is `piecewise(1, SN38_level > 0, 0)` in Antimony; both RoadRunner and AMICI accept it (AMICI logs "root functions identically 0" at the first step: harmless). Test the derivatives with the level at 0 and above.
* **A literal `1 / 24` in the rate laws** is a parameter `r_decay` (0.041666666666666664, the same double) in the parameters file, so decays are plain "MA" reactions.
* **Fixed noise parameters (`sd_*`, `estimate = 0`) are declared sigmas**: `sigma_method: "fixed"`, `sigma_value` per observable in `Loss_config` (not model parameters, not rules); `compare_fits.score` already reads a non-estimated noise parameter as a declared sigma (`n_estimated 0`, `n_sigmas 12`). Check the engine line `360 block(s) ... + 0 estimated sigma(s) = 44` and that the fitted spec has `LM`.
* **Observables with a scale are one rule each** when the scale parameter belongs to one observable (`pATM_au := scale_patm_au * (...)`), the mRNA folds with `+ 1`; the log of the problem shows which observable has which scale in `measurements.tsv`.
* **AMICI builds one model per condition here**: the drug levels are parameter values inside the SBML, so the shared-model hash differs for every condition: 73 builds of about 25 s (30 min) the first time, cached afterwards (`results/<Model>/amici_models`). The direct route imports PEtab once (2 min).
* **Do not run the direct route in parallel**: it uses every core (21 CPU-minutes for a 2-minute smoke test); three at once took 170 s per call instead of 8 and all three hit the 5400 s timeout. Run it alone (`DIRECT_ONLY=1`), the PyAntiGen lanes in parallel.
* **A fit killed by `timeout` writes no result file**: three Nelder-Mead runs of 8,000 evaluations were stopped at 7,183 of 7,200 s with nothing saved. Size the budget from the measured evaluation rate under the real load (0.5 s alone, 0.9 s with other jobs) and give the timeout 2x headroom. Never edit `run_all_fits.sh` while lanes are running it (bash reads a script as it goes: "syntax error near unexpected token `done'" in the middle of a lane).
* **Levenberg-Marquardt raises when its budget is spent** ("the LM fit did not converge ... evaluation budget spent") and nothing is saved: from one start it needed 247 evaluations, the others 133 and 146. Give LM a larger budget than L-BFGS-B (400 against 150 here).
* **With declared sigmas the objective is flat to 0.1 around the optimum**: L-BFGS-B stops on its budget at +0.05 to +0.2 with two to five parameters still 0.1 to 0.3 decades away, LM is on it at +0.002. The direct route does the same start by start, so a gap between a budgeted L-BFGS-B fit and PEtab's value is the budget's.
* **A published point can be a minimum the line search cannot improve**: the direct route "fails" its line search after 35 evaluations from it, PyAntiGen's L-BFGS-B and LM converge in 2 to 3.
* **Negative measurements of a linear observable** (228 of 1,733, normal noise) are fine for the likelihood; `plot_fits` puts them on the log axis' floor (1e-6).
* **Compression**: the definition is 5.0x smaller than the SBML in bytes, 1.2x after gzip (the loop removes the repetition that gzip also removes), and still 1.6x larger than clean Antimony; the estimation problem is 0.34x PEtab's tables because the replicates are columns.
