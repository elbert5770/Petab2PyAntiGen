# Survey: events, piecewise functions and data variance in the PEtab benchmark collection

What the 35 problems of `petab-benchmark-problems` contain, how that maps onto PyAntiGen's schedules and loss, and what to improve.
Everything about the PEtab problems comes from `tools/survey/` (libsbml + pandas over each `model.xml` and the TSV tables), so it can be
re-run. Everything about PyAntiGen comes from **reading** its code and docs (`input_schedule.py`, `Segmented.py`, `scaled_time.py`,
`Optimize.py`, `Analytic_gradient.py`, `Fit_lm.py`, `docs/*.md`) and the Elbert 2022 examples (`PyAntiGenv2_Examples`,
`docs/Writing_events.md`). Statements marked *(read)* were not confirmed by running PyAntiGen; those marked *(ran)* were.

## 1. Summary

* **Discontinuities are rare and mostly clock-driven.** 12 of 35 problems have a `piecewise` or an `<event>`; 23 are smooth ODEs. Of
  the 12, nine are purely a function of `time` (a schedule can replace them), one (Alkan) is a per-condition flag that is constant
  during a run, and two involve the *state* (Smith, Liu), which a schedule cannot express.
* **The hard cases are the moving ones, not the many-switch ones.** Two problems *estimate* a switch time (Beer: 19 lag times;
  Oliveira: `t_1`, `t_2`). That is what `InputSchedule.moving` plus the scaled-time AMICI gradient exist for, and neither problem is
  converted yet. Oliveira's bounds and data run into two of the schedule's own rules (section 2.4).
* **Noise comes in four families** (section 3): every sigma fixed (11 problems), plain estimated sigma per observable (17), estimated
  sigma built from several parameters (3), and sigma that depends on the model output (4). LM needs the first; the second can be made
  LM-compatible; the last two cannot be expressed with the one scalar sigma per block that PyAntiGen's loss has.
* **Three silent hazards in the loss**, all *ran* (`tools/survey/check_loss.py`, section 6): a per-point sigma column was collapsed to its
  RMS; `noise_formula` and `sigma_method: "relative"` did not enter the block objective that every fit uses (and `noise_formula` can only
  name a scalar); and this repo's reference scorer raises on state-dependent noise (`NameError: name 'Sphinga' is not defined` on Armistead).
  **The first two are now fixed in PyAntiGen** (section 6, "After the fix"): `noise_column` is scored per point, and the other two options
  raise instead of being ignored. The third is in this repo's `reference.py` and is not yet changed.

Top recommendations, in order (details in section 5):

1. Make the engine refuse, or implement, output-dependent sigma, instead of ignoring `noise_formula` / `"relative"`.
2. Carry per-point sigma through the block (a `sigma_column`), so 5 problems score and fit as PEtab does.
3. LM with profiled sigmas: exact for one pooled sigma (6 problems, no hard-coded `PETAB_SIGMA`), a refresh scheme for several.
4. Converter: turn `piecewise(..., time - X < 0, ...)` rules into an `InputSchedule` automatically (9 problems), instead of the
   hand-written event text of Weber or the dropped events of Smith.
5. Decide the policy for state-triggered discontinuities (Smith's kink, Liu's guard): the event-free AMICI route refuses events.

## 2. Events and piecewise functions

### 2.1 Inventory

No problem has an algebraic rule, an event delay, an event priority or a non-persistent trigger, and none uses `abs/floor/ceil/rem`
or a relational operator outside a `piecewise`. So only `piecewise` and `<event>` need attention. Rate rules occur in Liu (7) and
Oliveira (1).

| class | problems | what the SBML does | switch time comes from |
|---|---|---|---|
| **A. Input switched on at a time** | Brannmark, Isensee (8 inputs), Weber (4), Raimundez (3) | `level * piecewise(0, time - T < 0, 1)` | a condition column (`insulin_time_1`, `Fsk_time`, `PdBu_time`), or `T = 0` |
| **B. Lag with an estimated time** | Beer | `piecewise(0, time - tau < 0, 1)` | **`tau` is estimated, one per condition: 19 conditions, 19 taus, bounds 1e-5 to 1e5** |
| **C. Estimated change points** | Oliveira | `beta := piecewise(beta_0, time < t_1, piecewise(beta_1, time < t_2, beta_2*m + beta_1*(1-m)))` | **`t_1` in [9, 40] and `t_2` in [40, 191], both estimated** |
| **D. Piecewise-constant parameters, fixed change points** | Giordano | 15 rates, each a sum of 4-5 `piecewise` over `time <= k + initialTimeManual` (55 in all) | constants 4, 12, 22, 28, 38, 50 d; `initialTimeManual = 0` |
| **E. Smoothed step** | Chen | step at 1800 / 2660 min with a 0.01-min sine ramp (`sin(50 pi (t - 1799.99))` times a difference of two `piecewise`); 18 `piecewise` | constants |
| **F. Ramp then cut-off** | Fujita | `piecewise(EGF_rate*time + EGF_0, time <= EGF_end, 0)` | condition column `EGF_end` (60 or 3600) |
| **G. Flag on a parameter** | Alkan | `k + k_sn38 * piecewise(1, SN38_level > 0, 0)` in a rate law | none: `SN38_level` is constant within a condition, nothing switches during a run |
| **H. State threshold (kink)** | Smith | `k * Akt * piecewise(PIP3 - basal, PIP3 > basal, 0)` in two rate laws, i.e. `max(0, PIP3 - basal)` | **a state crossing a level** |
| **I. Time-triggered events** | Smith | three events: `time >= t_ins` sets `Ins = 0`; `time >= 2880` sets `Ins = 499999`; `time >= 2895` sets `Ins = 0` | `t_ins` is a condition column (15, 30, 240, 960); the others are constants |
| **J. State-triggered event** | Liu | `U < 1e-8` sets `U = 0` (a numerical guard on the logistic term) | **a state** |
| smooth explicit time | Boehm (`exp(-k time)`), Fiedler (`k10 - k11 exp(-t/tau2)(exp(-t/tau1) - 1)`) | no discontinuity | n/a |

Related facts: pre-equilibration occurs in Brannmark, Isensee, Raimundez, Weber and Zheng, and the class-A switch times are relative
to the end of it (PEtab restarts the clock). Two problems have measurements at `time = inf`, a steady state (Blasi 252 rows,
Froehlich 9,169). The full per-problem table is in the appendix.

### 2.2 How PyAntiGen handles this today

What exists *(read; the 149-event SILK model of Elbert 2022 was run in the examples repo's checks, per `Writing_events.md`)*:

* `InputSchedule`: each switch is `anchor + sum(coefficient * moving quantity)`, exact and de-duplicated symbolically. It offers `step`,
  `periodic`, `linear_input` (a measured curve), state jumps (a bolus `A = A + dose`), `validate()` (switch order, minimum gap 1e-9),
  `check_box()` / `shrink_box()` for the optimizer's bounds, and `from_antimony_events()` to read `at (time >= ...)` text.
* The segmented backend integrates between switches with no root finding. `scaled_time` puts each segment on s in [0, 1], so AMICI
  differentiates through a *moving* switch time; the AMICI gradient and LM use it. `schedule_bounds` is `"warn"|"error"|"clip"|"ignore"`.
* The SILK model is the stress case and shows both failure modes of plain events: two events at one instant misfire depending on the
  solver tolerance, and two spellings of one time differ by an ulp.

What is **refused**, by design: a state trigger; `delay`/`priority`/non-persistent triggers; function calls or `piecewise` in a step's
expression (plain arithmetic only); two switches closer than `max(1e-9, 1e-12 t)`; a changed switch order inside the fitted box;
and, in the scaled-time model, *any model that still has events*, algebraic rules, and `time` inside a function definition. Known soft
spots: an observation exactly on a moving switch (one-sided gradient); a trigger already true at the start does not fire; a
pre-equilibration block may not contain a switch.

### 2.3 Mapping the classes

| class | PyAntiGen construct | notes |
|---|---|---|
| A (Brannmark, Isensee, Weber, Raimundez) | `s.step(t_k, {input: level})`; the times are replicate parameters set in `Update_parameters` (`s.moving(...)` only if a time is fitted, which none is here) | Weber is converted as hand-written `at (time >= T_PREEQUIL + h)` text in `Events.py`: readable by `from_antimony_events`, but not a schedule. Isensee is 123 conditions x 8 inputs, so the schedule should be generated from the table, one per condition |
| B (Beer) | in each condition's schedule one `moving` quantity (`tau_<cond>`); the input becomes a plain parameter that the step assigns | needs the AMICI gradient through a moving switch time in each of 19 simulations; `tau` in [1e-5, 1e5] ranges from "never switches" (beyond the data) to "switches at once" |
| C (Oliveira) | `s.step(0, {beta: "beta_0"})`, `s.step(t_1, {beta: "beta_1"})`, `s.step(t_2, {beta: "beta_2*m + beta_1*(1-m)"})` | arithmetic only, so it fits; see 2.4 for the two rules it runs into |
| D (Giordano) | five `s.step(k, {...})`, each setting up to 15 parameters; the 55 `piecewise` disappear | the compression is real; times are fixed, so no gradient subtlety |
| E (Chen) | a true `s.step(1800, ...)` replaces the sine ramp, or keep the rule as a pure function of `time` | the ramp is a workaround for the solver that a schedule makes unnecessary, but dropping it changes the model slightly and must be checked against PEtab's own simulation |
| F (Fujita) | a rate-rule input `EGF' = r_EGF`, with steps `r_EGF = EGF_rate` at 0 and `r_EGF = 0` at `EGF_end` ("quantities that follow the flows are rate rules") | not a `linear_input`: that takes fixed measured knots, and here the slope is a condition value |
| G (Alkan) | resolve at conversion: a plain parameter `SN38_on` per condition | no schedule; do not leave a `piecewise` of a parameter in the model |
| H (Smith kink) | stays in the rate law | AMICI turns it into an event, CVODE sometimes returns "root after reinitialization" (-99), knife-edge in the parameters. The README documents a looser-tolerance retry ladder; `(x + abs(x))/2` was tried and is worse |
| I (Smith events) | `s.step(t_ins, {Ins: 0})`, `s.step(2880, {Ins: 499999})`, `s.step(2895, {Ins: 0})` | currently *not simulated*, because every datum is at or before `t_ins` (tested). Correct for this data only, not a general solution |
| J (Liu) | no schedule form | a state-triggered event, see 2.4 item 5 |

### 2.4 Specific findings

1. **Oliveira: bounds that touch.** `t_1` in [9, 40] and `t_2` in [40, 191] meet at 40. A corner of the box is `t_1 = t_2 = 40`: two
   coincident switches, which `validate()` refuses and `check_box` reports (with `"clip"` it shrinks the box). The conversion needs
   `t_2 >= t_1 + delta`, not PEtab's bounds.
2. **Oliveira: an observation sits on the nominal switch.** The nominal `t_1` is 29.0 and the data are daily (0 to 59, ran), so there is an
   observation exactly on a moving switch, where the gradient is one-sided (`Writing_events.md`, rule 6). The nominal point is where a
   fit is first evaluated. Also `t_2` affects no datum while it is above 59, and its nominal value is 100: that is about 87% of its
   linear range (59 to 191 out of 40 to 191), where it is unidentifiable.
3. **Beer: 19 estimated switch times and 27,132 measurements.** Each of the 19 simulations has one switch, but the fit has 19 different
   `tau` to differentiate. The first fit will show whether the scaled-time AMICI model is practical at this size; PyAntiGen's own note is
   that the gradient cost grows with the parameters differentiated.
4. **A `piecewise` of `time` written into the model is not a schedule** *(read)*. The scaled-time route refuses leftover events, and
   substituting `sched_clock` for `time` inside a `piecewise` would hand AMICI events on `sched_clock`. For classes A to D the converter
   must remove the rule and give the schedule plain parameters to assign. A guard would catch a mistake: "solver settings carry a
   schedule, but the model text still contains a `piecewise` with `time`".
5. **Liu cannot use the AMICI/LM route** *(read: `scaled_time` raises "the model still has N events")*. Its one event is a state-triggered
   numerical guard. Options: keep it on RoadRunner with a gradient-free method; drop it and test whether the fit changes; or
   implement state events in the segmented runner (root find, then the standard sensitivity jump
   `S+ = S- + (f- - f+) d t_event / d p`). The last would also cover Smith's threshold if that were an event rather than a kink.
6. **Pre-equilibration clock.** PEtab restarts `time` after the pre-equilibration; Weber and Raimundez write "input off" as `time < 0`.
   The converter shifts every time by `T_PREEQUIL` (README, Weber). A per-block time origin in the schedule would remove the shift
   and the rule that a pre-equilibration block "must not contain a switch".
7. **`time = inf` measurements** (Blasi, Froehlich). The reference simulator does `np.isclose` on a time grid and will not take them
   *(read)*; PyAntiGen has no steady-state datum, only a long integration block.

## 3. How data variance is handled

### 3.1 Taxonomy

PEtab states noise in two places: `noiseFormula` in `observables.tsv` (an expression, with placeholders `noiseParameter<i>_<obs>`)
and `noiseParameters` in `measurements.tsv` (per row: a number, or the id of a parameter). I substituted the row values into the formula
for every (observable, distinct `noiseParameters`) pair and classified what the resulting sigma depends on
(`tools/survey/noise_classes.py`). All 35 problems use `noiseDistribution = normal`; log-normal data are expressed as a `log`/`log10`
observable transformation (8 problems).

| family | problems | sigma is | estimated? |
|---|---|---|---|
| **N1a** one constant | Smith (`noiseFormula = 1.0`), Froehlich (1), Rahman (1) | the same number for every row | no |
| **N1b** constant per observable | Raimundez (79 observables, one number each) | a number per observable | no |
| **N1c** fixed *parameter* | Alkan (12), Oliveira (2) | a parameter with `estimate = 0` | no |
| **N1d** per-point numbers | Bruno, Chen, Crauste, Fujita, SalazarCavazos | a different number on **every row** (up to 28 distinct values per observable; Chen 0.1 to 14.1, Crauste 64 to 2.4e4) | no |
| **N2a** one estimated sigma for the whole problem | Zheng (15 observables), Sneyd (9 conditions), Blasi (16, log), Borghans (log10), Elowitz (log10), Perelson (log10) | a single `sigma` | yes |
| **N2b** estimated per observable / group | Bachmann (12 sigmas, log10), Beer, Bertozzi, Boehm, Brannmark, Giordano, Okuonghae, Schwen (log10), Zhao (7, one per dataset) | one sigma per observable or dataset, constant | yes |
| **N2c** mixed fixed and estimated | Weber (5 estimated, 3 fixed), Lucarelli (12 estimated, 53 fixed numbers) | per observable | partly |
| **N3** sigma from several parameters | Fiedler (`s_gel * sigma_obs`), Isensee (`np1 * s_global * rho`; `s_global` is also in the observable formula), Laske (`3.1 * scale_sigma`; two log observables) | a product of parameters, some shared with the mean | yes |
| **N4** sigma depends on the output | Armistead (`sd * y`), Raia (`sd_abs + sd_rel * y`), Lang (`a + b * y`, 16 observables), Liu (`sqrt(sa^2 + (sb * y)^2)`) | a function of the simulated value | yes |

Totals: 11 problems with no estimated sigma (N1), 24 with at least one (17 N2, 3 N3, 4 N4). Log-scale observables: Bachmann, Blasi,
Borghans, Elowitz, Laske, Lucarelli, Perelson, Schwen. Estimated sigma *and* the per-row structure of the data both occur: Lucarelli has
both fixed numbers and estimated sigmas.

### 3.2 What each family means for the optimizer

* **N1 (fixed).** The loss is exactly `const + 0.5 r.r` with `r = (y - yhat)/sigma`. This is least squares, so LM applies, with exact
  chain-rule Jacobian when observables are bare result columns. This is the best case, if the sigma can be stated per point (N1d).
* **N2a (one pooled sigma).** The profile likelihood is `(n/2) ln(SSE/n)`, which is monotone in SSE, so the minimizer is the
  minimizer of the **unweighted** SSE. LM can run with any sigma (1 will do) and the profiled NLL is evaluated afterwards. Zheng's
  `PETAB_SIGMA = 0.0023394668...` was needed only because the engine insists on a declared sigma; it is a number taken from a previous fit.
* **N2b, N2c (several estimated sigmas).** The profile is `sum_g (n_g/2) ln SSE_g`. Its gradient is `sum_g (1/(2 sigma_g^2)) grad SSE_g`
  with `sigma_g^2 = SSE_g / n_g` held at its current value (envelope theorem), i.e. the gradient of a weighted least-squares problem
  whose weights are refreshed at each point. So LM can step with `J_g / sigma_g` and `r_g / sigma_g`, with the weights re-estimated at
  each trial point and the accept/reject test made on the true concentrated NLL. The Gauss-Newton Hessian is then exact for the weighted problem, and misses a rank-one term per
  block, `-(2 / (n_g sigma_g^4)) (J_g^T r_g)(J_g^T r_g)^T`, which is cheap to add and vanishes at the optimum when there is a single block.
  This is my derivation and has not been tested.
* **N3 (sigma shares parameters with the mean).** Not profilable: sigma moves with parameters that also move the prediction. The NLL
  `sum [(r/sigma)^2/2 + ln sigma]` is not a sum of squares. It needs a gradient method with `d sigma / d theta`, or LM on augmented
  residuals (the Data2Dynamics device: append `sqrt(2 ln sigma + C)`, `C` large enough to keep it real).
* **N4 (sigma depends on the output).** Same as N3 with `sigma(yhat(theta))`; the chain rule through `yhat` is needed, and
  freezing sigma at the current prediction drops a term that is not small for proportional noise.
* **Log-scale observables (8 problems).** The residual is on the log scale and sigma is a log-scale sigma; the engine does this with a
  callable observable such as `np.log10(np.maximum(predicted, 1e-12))` (ANALYTIC_GRADIENT.md). Only the observable is differenced for
  the Jacobian. The floor `1e-12` must be compared with PEtab's behaviour at zero.

### 3.3 What PyAntiGen does today *(read, except where marked)*

| capability | where | state |
|---|---|---|
| estimated sigma per observable, profiled out | default | works; reports `(n/2) ln(SSE/n)`; PEtab's parameter count reproduced (Weber 31 + 5, Zhao 21 + 7) |
| one sigma shared by several observables | `"sigma_pool"` on observable entries | works (Zheng, 15 observables) |
| one sigma shared across simulations | `"sigma_block"` on loss elements | works (Sneyd, Weber) |
| declared sigma (scalar) | `"sigma_method": "fixed"`, `"sigma_value"` | works; needed by LM (`Fit_lm`, `Backend.resolve_sigma_floor`) |
| per-point sigma from a data column | `"noise_column"` | **was** reduced to its RMS (objective not PEtab's; LM residual wrong by up to 74% on a point, section 6). **Now** exact: `0.5 sum w (r/sigma_i)^2 + sum w ln sigma_i`, with its residual form and gradient |
| sigma from a name in the eval context | `"noise_formula"` | **was** only in the older per-element `contrib`, not in the block objective (*ran*: identical with and without it; scalar-only, so it could never express N3/N4). **Now raises** `ValueError` when blocks are collected |
| relative (proportional) sigma | `"sigma_method": "relative"` | **was** the same (*ran*). **Now raises** `ValueError`; the message suggests `noise_column` with `sigma_value` times the measured value |
| per-point weights | `"weight_column"` | works as `sum w r^2` with `n_eff = sum w`. *Ran:* with `w = 1/sigma_i^2` and `sigma_value = 1` the block SSE is exactly `sum (r/sigma_i)^2`, and the objective differs from PEtab's only by `sum ln sigma_i` (section 6) |
| LM | `method: "LM"` | needs every sigma declared; with a profiled or pooled sigma it stops at "no evaluable start" (README, SKILL.md) |
| floors on sigma | `sigma_floor` `"cap"`/`"fixed"` | the AMICI long stages (multistart, profile, FIM) force `"fixed"` |

## 4. State of the converter in this repo

* Noise is handled by hand per problem (`Loss_config.py`), using exactly the options in 3.3. The five converted problems cover
  N1a (Smith), N1c-like (Weber's three fixed), N2a (Zheng, Sneyd) and N2b/N2c (Zhao, Weber). N1d, N3 and N4 are untouched.
* Time-driven inputs: Weber as event text, Smith dropped, Zhao/Zheng/Sneyd have none. **No problem uses `InputSchedule` yet.**
* `reference.log_likelihood` evaluates `noiseFormula` with parameters and placeholders only, so a formula that mentions a state or
  the observable fails (ran: Armistead). `reference.simulate_petab` cannot take `time = inf`. It handles `lin/log/log10`, normal
  noise, pre-equilibration by `steadyState`, and RoadRunner's native `piecewise`/events, which makes it the right oracle for
  schedule-versus-SBML equivalence tests.
* `emit.effective_condition_values` and `emit.varying` already resolve per-condition overrides by evaluating the SBML. That is the same
  device needed for class G and for turning condition time columns into schedule parameters.

## 5. Recommendations

### Loss and optimizer (PyAntiGen)

1. **Fail loudly.** *Done* (PyAntiGen `Optimize._reject_unsupported_noise`): `noise_formula` and `sigma_method: "relative"` raise when blocks
   are collected. Before, they were accepted and had no effect on the objective (section 6, A).
2. **Per-point sigma.** *Done*, through the existing `noise_column` rather than a new `sigma_column`: `_record_block` stores `w / sigma_i^2` as the
   SSE weight, `w` as the count and `sum w ln sigma_i` as a fifth block element that `concentrated_nll` and the LM constant add. This makes 5
   problems exact (Bruno, Chen, Crauste, Fujita, SalazarCavazos) once the converter passes the sigmas; the residual sink and the Jacobian rows
   `-J_i / sigma_i` follow. The `weight_column = 1/sigma_i^2` workaround still works but is no longer needed.
3. **LM without a hard-coded sigma.** (a) If one profiled block covers all data (N2a: Zheng, Sneyd, Blasi, Borghans, Elowitz, Perelson)
   step on the unweighted SSE and report the profiled NLL at the end; remove `PETAB_SIGMA`. (b) For several profiled blocks
   (N2b/N2c, about 11 problems) refresh the block sigmas at each accepted point and accept on the concentrated NLL (3.2). One
   `lm_fit` would then cover every N2 problem, which is the largest family, and the AMICI Jacobian is already available.
4. **Output-dependent and structured sigma (N3, N4: 7 problems).** A block kind `sigma(y; theta)` with a callable or expression, scored as
   `r/sigma + ln sigma`, gradient by the chain rule through `y` and `theta`; LM through augmented residuals or Fisher scoring.
   Lower priority than 1 to 3 (7 of 35, and they have the most complex models), but it is the only way to convert them correctly.
5. **Keep both objectives comparable.** The profiled and declared forms differ by constants (documented); add a helper that returns PEtab's
   log-likelihood from any block (including `sum ln sigma_i`), so the `benchmarks/compare_fits.py` bookkeeping lives in one place.

### Events and schedules (PyAntiGen and the converter)

6. **Generate the schedule, do not translate the rule** (classes A to D, 9 problems). Detect `piecewise(v, time - T < 0, w)` patterns
   (nested, and sums as in Giordano), resolve `T` against the SBML value, a condition column or an estimated PEtab parameter
   (`moving`), emit steps, and remove the rule's `piecewise` from the model text. Add the guard of 2.4 item 4.
7. **Estimated switch times (B, C): add a test with a finite-difference check** of the AMICI gradient with respect to `tau` / `t_1` / `t_2`
   on Oliveira (small, 60 days, 2 observables), before Beer. Oliveira needs `t_2 >= t_1 + delta` bounds and an observation that is not
   on the nominal switch (shift `t_1` off 29.0, or accept the one-sided gradient).
8. **A per-block time origin** for the schedule (2.4 item 6), so the pre-equilibration offset is not a convention in each problem.
9. **Ramp helper** `s.ramp(t0, t1, variable, slope)` for class F, compiling to a rate rule with steps.
10. **State-triggered discontinuities.** Choose between (a) state events in the segmented runner with the sensitivity jump, (b) a smooth
    surrogate with a stated error for kinks like Smith's, (c) documenting that these problems run on RoadRunner/AMICI-with-events only. Smith
    already works through AMICI's own event handling with a retry ladder; Liu has no route to LM today.
11. **Steady-state datum** (`time = inf`) as a first-class observation, for Blasi and Froehlich.

### Converter (this repo)

12. **Make the noise classifier part of `emit`**: the logic in `tools/survey/noise_classes.py` already assigns each problem to a family;
    emit the `Loss_config` for N1 and N2 automatically (sigma values, pools, blocks), and refuse N3/N4 until the engine supports them.
13. **Extend `reference.log_likelihood`** to evaluate noise formulas against the simulated observable and states, and `simulate_petab`
    to `time = inf` (use `steadyState`), so every family has an oracle.
14. **Conversion order** for the 30 remaining problems, by what they need from the above:
    * *Ready now* (smooth; noise N1a or N2): Bachmann, Bertozzi, Boehm, Borghans, Elowitz, Lucarelli, Okuonghae, Perelson, Rahman,
      Schwen. (Item 3 makes their LM fits possible; the profiled/L-BFGS-B route works today.)
    * *Need item 2 only* (per-point sigma; the fit is right with the weight workaround): Bruno, Crauste, SalazarCavazos.
    * *Converter only*: Alkan (class G: a per-condition flag, N1c).
    * *Need item 6* (generated schedules): Brannmark, Giordano, Isensee, Raimundez; Fujita (also item 9); Chen (also item 2).
    * *Need item 11* (steady-state data, `time = inf`): Blasi, Froehlich.
    * *Need item 4* (N3/N4 noise): Armistead, Raia, Lang, Fiedler, Laske; Liu (also item 10).
    * *Need item 7* (estimated switch times): Oliveira first, then Beer.
    * Large models (not what this survey is about, but they set the cost): Froehlich (1,396 species), Chen (500), Lang (669 reactions).

## 6. Checks run

`tools/survey/check_loss.py` calls the engine's own `loss_function_evaluated` / `concentrated_nll` (PyAntiGen 2.3.1.dev0) on a synthetic
simulation (21 points, `y = 10 + 5t`, data with 5% proportional noise).

**A. Do `noise_formula` and `"relative"` change the objective the fits use?** No.

| loss entry | legacy per-element value | block `[sse, n, known sigma]` | `concentrated_nll` (the fit objective) |
|---|---|---|---|
| default (profiled) | 0.0011 | [57.27, 21, none] | 10.5342 |
| `noise_formula="sig"` | 5.6801 | [57.27, 21, none] | **10.5342** |
| `sigma_method="relative", 0.05` | 0.3611 | [57.27, 21, none] | **10.5342** |
| `sigma_method="fixed", 0.5` | 5.4543 | [57.27, 21, 0.5] | 99.9838 |

Only the legacy value moves; the block objective is identical to the default, so a fit would proceed as if no noise model had been
given. (PEtab's proportional sigma `0.05 y` would score 16.908 on the same data.) `noise_formula` additionally raised `TypeError` when it
named a per-point column: it only accepts a scalar.

**B. Does `noise_column` give the per-point NLL?** *Before the fix:* No, it gave the single-RMS-sigma NLL (sigma_i from 0.5 to 3.0):

| | value |
|---|---|
| per-point Gaussian NLL (what PEtab computes) | 16.9084 |
| single sigma = RMS(sigma_i) = 1.9067 | 21.4293 |
| engine `concentrated_nll` with `noise_column` | **21.4293** |

The LM residual vector the engine would build (`sink / one scalar sigma`) has `0.5 r.r = 7.877` against the correct 7.584, and is wrong
by up to **74%** on individual points. The workaround is confirmed: `weight_column = 1/sigma_i^2` with `sigma_value = 1` gives block
SSE 15.1674 = `sum (r/sigma_i)^2` exactly, objective 7.5837, and PEtab's value minus the engine's is 9.3247 = `sum ln sigma_i` to six decimals.

**After the fix** (same script, PyAntiGen working tree, tests in `tests/engine/test_point_sigma.py`):

| | before | after |
|---|---|---|
| `noise_formula="sig"` | accepted, objective 10.5342 (as default) | `ValueError`: not supported by the likelihood blocks |
| `sigma_method="relative"` | accepted, objective 10.5342 | `ValueError` |
| engine objective with `noise_column` | 21.4293 | **16.9084** = the per-point NLL |
| LM `0.5 r.r` | 7.877 (up to 74% off per point) | **7.5837**, no error per point |
| `noise_column` missing from the data, or a scored sigma <= 0 or NaN | silently estimated or dropped from the RMS | `ValueError` |

## 7. Caveats

* Apart from the checks in section 6, no PyAntiGen run was made for this survey; items marked *(read)* are still unconfirmed.
* The classification of noise families (3.1) and the discontinuity classes (2.1) were done by script on the SBML and TSV files, then the
  hand-assigned labels in `tools/survey/make_table.py` were checked against the printed formulas. The counts in section 1 add up
  (11 + 17 + 3 + 4 = 35).
* PEtab v1 semantics are assumed; no problem in the collection uses `experiments.tsv` (v2).
* AMICI-specific statements come from the PyAntiGen docs and README of this repo; AMICI was not run.

## Appendix: all 35 problems

DISC: classes of 2.1. NOISE: families of 3.1. "log obs" lists the observable transformations other than `lin`.

| problem | species / reactions | conditions | est. params | obs. rows | discontinuity | noise class | log obs | pre-eq | time=inf |
|---|---|---|---|---|---|---|---|---|---|
| Alkan_SciSignal2018 | 36 / 96 | 73 | 44 | 1733 | flag (SN38>0, per condition) | N1 fixed params |  |  |  |
| Armistead_CellDeathDis2024 | 4 / 8 | 2 | 14 | 58 | - | N4 sd*y |  |  |  |
| Bachmann_MSB2011 | 25 / 36 | 36 | 113 | 541 | - | N2 est, groups | log10 |  |  |
| Beer_MolBioSystems2014 | 4 / 4 | 19 | 72 | 27132 | time step, ESTIMATED tau (19) | N2 est, groups |  |  |  |
| Bertozzi_PNAS2020 | 3 / 2 | 2 | 8 | 22 | - | N2 est, groups |  |  |  |
| Blasi_CellSystems2016 | 16 / 32 | 1 | 9 | 252 | - | N2 est, single | log |  | yes |
| Boehm_JProteomeRes2014 | 8 / 9 | 1 | 9 | 48 | smooth time input | N2 est, groups |  |  |  |
| Borghans_BiophysChem1997 | 3 / 8 | 1 | 23 | 111 | - | N2 est, single | log10 |  |  |
| Brannmark_JBC2010 | 9 / 11 | 8 | 22 | 43 | time step, condition times | N2 est, groups |  | yes |  |
| Bruno_JExpBot2016 | 7 / 6 | 6 | 13 | 77 | - | N1 per-point numbers |  |  |  |
| Chen_MSB2009 | 500 / 827 | 4 | 155 | 120 | time step, fixed, sine-smoothed | N1 per-point numbers |  |  |  |
| Crauste_CellSystems2017 | 5 / 12 | 1 | 12 | 21 | - | N1 per-point numbers |  |  |  |
| Elowitz_Nature2000 | 8 / 16 | 1 | 21 | 58 | - | N2 est, single | log10 |  |  |
| Fiedler_BMCSystBiol2016 | 6 / 6 | 3 | 22 | 72 | smooth time input | N3 est, structured |  |  |  |
| Froehlich_CellSystems2018 | 1396 / 2686 | 9570 | 4231 | 9169 | - | N1 constant |  |  | yes |
| Fujita_SciSignal2010 | 9 / 11 | 16 | 19 | 144 | ramp + cutoff, condition time | N1 per-point numbers |  |  |  |
| Giordano_Nature2020 | 13 / 13 | 5 | 50 | 313 | piecewise-constant params, fixed times | N2 est, groups |  |  |  |
| Isensee_JCB2018 | 25 / 43 | 123 | 46 | 687 | time step x8, condition times | N3 est, structured |  | yes |  |
| Lang_PLOSComputBiol2024 | 124 / 669 | 1 | 294 | 9600 | - | N4 a+b*y |  |  |  |
| Laske_PLOSComputBiol2019 | 41 / 52 | 3 | 13 | 42 | - | N3 est, structured | log |  |  |
| Liu_IFACPapersOnLine2025 | 0 / 0 | 2 | 9 | 100 | STATE event (U<1e-8) | N4 sqrt(a^2+(b*y)^2) |  |  |  |
| Lucarelli_CellSystems2018 | 33 / 57 | 16 | 84 | 1755 | - | N2 est + fixed mix | log10 |  |  |
| Okuonghae_ChaosSolitonsFractals2020 | 9 / 10 | 1 | 16 | 92 | - | N2 est, groups |  |  |  |
| Oliveira_NatCommun2021 | 9 / 12 | 1 | 12 | 120 | time step, ESTIMATED t_1,t_2 | N1 fixed params |  |  |  |
| Perelson_Science1996 | 4 / 5 | 1 | 3 | 16 | - | N2 est, single | log10 |  |  |
| Rahman_MBS2016 | 7 / 16 | 1 | 9 | 23 | - | N1 constant |  |  |  |
| Raia_CancerResearch2011 | 14 / 16 | 4 | 39 | 205 | - | N4 a+b*y |  |  |  |
| Raimundez_PCB2020 | 22 / 67 | 174 | 136 | 627 | time step at t=0 | N1 constant per observable |  | yes |  |
| SalazarCavazos_MBoC2020 | 75 / 618 | 4 | 6 | 18 | - | N1 per-point numbers |  |  |  |
| Schwen_PONE2014 | 11 / 14 | 19 | 30 | 286 | - | N2 est, groups | log10 |  |  |
| Smith_BMCSystBiol2013 | 133 / 367 | 35 | 25 | 62 | time events + STATE kink | N1 constant |  |  |  |
| Sneyd_PNAS2002 | 6 / 10 | 9 | 15 | 135 | - | N2 est, single |  |  |  |
| Weber_BMC2015 | 7 / 21 | 3 | 36 | 135 | time step, condition times | N2 est + fixed mix |  | yes |  |
| Zhao_QuantBiol2020 | 5 / 3 | 7 | 28 | 82 | - | N2 est, groups |  |  |  |
| Zheng_PNAS2012 | 15 / 60 | 2 | 46 | 60 | - | N2 est, single |  | yes |  |
