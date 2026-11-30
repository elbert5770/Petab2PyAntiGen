"""A PEtab problem straight through AMICI, without PyAntiGen: the baseline PyAntiGen's AMICI path is measured against.

    python benchmarks/amici_direct.py --problem Zhao_QuantBiol2020 --spec OPTIMIZATION_Zhao

Imports the untouched PEtab problem with AMICI's PEtab importer (compiled once), then runs L-BFGS-B on the log10 parameters
with AMICI's likelihood and sensitivities (``simulate_petab``), from the same perturbed start as
``benchmarks/fit_problem.py`` (seed 1, x * 10**U(-0.3, 0.3) in the PyAntiGen spec's parameter order). Every parameter PEtab
estimates is free, including its noise parameters (``sigma``, ``sd_*``), which start at their maximum-likelihood value for
the starting parameters: started at their nominal values while the residuals are far larger, the joint (theta, sigma)
problem is badly conditioned and L-BFGS-B stops early at a poor point. PyAntiGen's profiled sigma has no such problem.

Run in WSL/Linux with AMICI and the ``petab`` package (a venv layered on AMICI's, plus ``pip install petab``; see the
README, "AMICI (WSL)"):

    PATH=/opt/venv/bin:$PATH python benchmarks/amici_direct.py --problem Zheng_PNAS2012 --spec OPTIMIZATION_Zheng

Paths: PYANTIGEN_DIR, PETAB_BENCHMARK_DIR, AMICI_OUT override the defaults (sibling checkouts, ~/amici_direct).
Writes benchmarks/<problem>/fits/direct_amici_lbfgsb.json (``..._seed<n>.json`` for a start other than seed 1).
"""
import argparse
import json
import logging
import math
import os
import platform
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [os.environ.get("PYANTIGEN_DIR", str(ROOT.parent / "PyAntiGen")), str(ROOT), str(HERE)]

import numpy as np
from scipy.optimize import minimize
import petab.v1 as petab

# petab's SbmlModel passes an ASTNode to sympify_sbml where the installed sbmlmath wants an object with getMath(), and its own isinstance test on the node fails (two
# libsbml copies in the layered environment: a version mismatch that only shows for a model with an initial assignment on a parameter, Liu): re-parse the formula in
# this interpreter's libsbml and hand over a holder.
try:
    import libsbml as _libsbml
    import petab.v1.models.sbml_model as _petab_sbml_model

    _sympify_sbml = _petab_sbml_model.sympify_sbml

    class _MathHolder:
        def __init__(self, node):
            self._node = node

        def getMath(self):
            return self._node

        def getLevel(self):
            return 3

        def getVersion(self):
            return 2

    def _sympify_sbml_compat(obj):
        if hasattr(obj, "getMath"):
            return _sympify_sbml(obj)
        return _sympify_sbml(_MathHolder(_libsbml.parseL3Formula(_libsbml.formulaToL3String(obj))))

    _petab_sbml_model.sympify_sbml = _sympify_sbml_compat
except (ImportError, AttributeError):
    pass
import amici
from amici.importers.petab.v1 import import_petab_problem
from amici.sim.sundials.petab.v1 import simulate_petab, LLH, SLLH

logging.getLogger("amici").setLevel(logging.ERROR)
for name in list(logging.root.manager.loggerDict):
    if name.startswith("amici"):
        logging.getLogger(name).setLevel(logging.ERROR)

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--problem", default="Zheng_PNAS2012")
ap.add_argument("--spec", required=True, help="the PyAntiGen Optimization whose parameters and order define the start")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--yaml", default=None, help="a variant of the PEtab problem (problem.yaml) to fit instead of the benchmark's")
ap.add_argument("--out", default=None, help="folder for the result (default benchmarks/<problem>/fits)")
ap.add_argument("--max-evals", type=int, default=6000, help="evaluation budget (L-BFGS-B maxfun)")
ap.add_argument("--fail-value", type=float, default=1e10, help="objective given to a point AMICI cannot integrate at any tolerance of --retry (a zero gradient: the line search backs off, as in "
                "PyAntiGen's engine); 0: raise instead")
ap.add_argument("--rtol", type=float, default=None, help="solver relative tolerance (default: AMICI's)")
ap.add_argument("--wall", type=float, default=None, help="wall-time budget in seconds: the best point found so far is the result when it is spent (Chen: one gradient costs minutes)")
ap.add_argument("--klu", action="store_true", help="sparse (KLU) linear solver, for a large sparse network (Chen: 500 states, 5x faster than AMICI's dense default)")
ap.add_argument("--atol", type=float, default=None, help="solver absolute tolerance (default: AMICI's, 1e-16)")
ap.add_argument("--fsa-rtol", type=float, default=None, help="relative tolerance of the sensitivities (default: AMICI's; Lang needs it looser than the states')")
ap.add_argument("--fsa-atol", type=float, default=None, help="absolute tolerance of the sensitivities (default: AMICI's)")
ap.add_argument("--retry", type=lambda v: [tuple(float(x) for x in pair.split(":")) for pair in v.split(",")], default=[],
                help="looser rtol:atol pairs to retry a failed integration with, e.g. 1e-6:1e-8,1e-5:1e-7")
args = ap.parse_args()

# --- the PyAntiGen spec: parameter names, order and bounds, so the start is the same point
project = ROOT / "problems" / args.problem
os.chdir(project)
sys.path.insert(0, str(project))
import AntiGen_paths                                                     # noqa: F401,E402
import Model_run                                                         # noqa: E402
from fit_problem import jittered_start                                  # noqa: E402

spec = Model_run.get_OPTIMIZATION(args.spec)
names = list(spec.param_names)
start = jittered_start(spec.x0, spec.bounds if isinstance(spec.bounds, dict) else None, args.seed)

# --- the PEtab problem, through AMICI
bench = Path(os.environ.get("PETAB_BENCHMARK_DIR", ROOT.parent / "petab-benchmark-problems"))
YAML = Path(args.yaml) if args.yaml else bench / "problems" / args.problem / "v1" / "problem.yaml"
prob = petab.Problem.from_yaml(str(YAML))
# AMICI does not import an observable that has different observable or noise parameters at different time points of one condition (Fiedler: a different gel at each time, so a
# different scale): PEtab's flattening gives each override its own observable (a no-op for a problem without such rows).
petab.flatten_timepoint_specific_output_overrides(prob)
t = time.time()
model = import_petab_problem(prob, output_dir=os.environ.get("AMICI_OUT", os.path.expanduser(f"~/amici_direct/{args.problem}")),
                             model_name=re.sub(r"\W", "_", args.problem) + "_direct")
print(f"RESULT import/compile: {time.time() - t:.1f} s")
solver = model.create_solver()
solver.set_sensitivity_order(amici.sim.sundials.SensitivityOrder.first)
solver.set_max_steps(2000000)           # AMICI's default step budget is small for a stiff network (PyAntiGen's default is 2e6 too)
if args.klu:
    solver.set_linear_solver(amici.sim.sundials.LinearSolver.KLU)
if args.rtol:
    solver.set_relative_tolerance(args.rtol)
if args.atol:       # Smith: the sensitivity integration fails ("too much work") at AMICI's default atol of 1e-16
    solver.set_absolute_tolerance(args.atol)
if args.fsa_rtol:   # Lang: a sharp switch makes the sensitivities of 294 parameters fail CVODES's error test at the states' tolerance
    solver.set_relative_tolerance_fsa(args.fsa_rtol)
if args.fsa_atol:
    solver.set_absolute_tolerance_fsa(args.fsa_atol)

pt = prob.parameter_df
assert set(pt.loc[pt["estimate"] == 1, "parameterScale"]) <= {"log10", "log", "lin"}, "this script fits log10, natural-log and linear parameters"
nominal = dict(zip(pt.index, pt["nominalValue"]))
estimated = list(pt.index[pt["estimate"] == 1])
free = names + [p for p in estimated if p not in names]                  # then the noise parameters
# The coordinates are the spec's (log10 or linear per parameter), so that both routes fit the same variables; without a per-parameter scale, PEtab's own.
# A "lin" parameter (Schwen: fragments, scaleElisa_*) is fitted as it is.
_scale = spec.parameter_scale if isinstance(spec.parameter_scale, dict) else None
is_log = {p: (_scale[p] == "log10") if _scale and p in _scale else pt.loc[p, "parameterScale"] in ("log10", "log") for p in free}
to_x = lambda p, v: math.log10(v) if is_log[p] else float(v)           # noqa: E731
from_x = lambda p, x: 10 ** x if is_log[p] else float(x)               # noqa: E731
lo = {p: to_x(p, float(pt.loc[p, "lowerBound"])) for p in free}
hi = {p: to_x(p, float(pt.loc[p, "upperBound"])) for p in free}
N = len(prob.measurement_df)

# objective priors (Schwen: parameterScaleNormal on six rate constants; Raimundez: parameterScaleNormal on 17 and laplace on 15 linear parameters):
# AMICI's likelihood does not include them, PEtab's objective does.
#   parameterScaleNormal(mean, sd):  nll += 0.5 ((x - mean) / sd)^2,  d/dx = (x - mean) / sd^2     x = the parameter on its scale (log10 for most)
#   laplace / parameterScaleLaplace(location, scale):  nll += |x - location| / scale,  d/dx = sign(x - location) / scale
#       (``laplace`` is a prior on the parameter itself: only implemented for a linear parameter, where it is the same thing)
PRIORS = {}
if "objectivePriorType" in pt:
    for p in free:
        kind = pt.loc[p, "objectivePriorType"]
        if isinstance(kind, str) and kind == "uniform" and not is_log[p]:      # a constant density inside its bounds (Lang): no value, no gradient
            continue
        if isinstance(kind, str) and kind:
            assert kind in ("parameterScaleNormal", "parameterScaleLaplace") or (kind == "laplace" and not is_log[p]),                 f"objective prior {kind} on {p} is not implemented"
            PRIORS[p] = (kind, *(float(v) for v in str(pt.loc[p, "objectivePriorParameters"]).split(";")))


def prior_value_and_gradient(x_of):
    """(nll, {parameter: d nll / d x}) of the priors at x_of[p] (the parameter on its scale)."""
    nll, grad = 0.0, {}
    for p, (kind, a, b) in PRIORS.items():
        if kind == "parameterScaleNormal":
            nll += 0.5 * ((x_of[p] - a) / b) ** 2
            grad[p] = (x_of[p] - a) / b ** 2
        else:
            nll += abs(x_of[p] - a) / b
            grad[p] = math.copysign(1.0, x_of[p] - a) / b if x_of[p] != a else 0.0
    return nll, grad


# a measurement on a log scale carries the Jacobian of its transformation in PEtab's density: a constant of the data
_trafo = prob.observable_df.get("observableTransformation")
JAC = 0.0
if _trafo is not None:
    for _o, _m in zip(prob.measurement_df["observableId"], prob.measurement_df["measurement"]):
        _k = str(_trafo.get(_o, "lin"))
        JAC += math.log(_m) if _k == "log" else math.log(_m * math.log(10)) if _k == "log10" else 0.0
# PyAntiGen prints the NLL without the Gaussian constants: N/2 ln(2 pi) for every point, and the N_est/2 that profiling a sigma
# leaves for the points of an ESTIMATED noise parameter (a declared sigma, estimate = 0, leaves n ln(sigma) + SSE/(2 sigma^2))
def _is_number(x):
    try:
        float(x)
        return True
    except (TypeError, ValueError):
        return False


if "noiseParameters" in prob.measurement_df:
    # a noise parameter that is one of the spec's own parameters (Laske, Raia: fitted jointly with the rest) leaves no profiling constant
    N_EST = int(prob.measurement_df["noiseParameters"].isin(set(estimated) - set(names)).sum())
else:                                       # sigma is in the observable table: a constant (Smith: 1.0), or a free parameter
    N_EST = 0 if all(_is_number(f) for f in prob.observable_df["noiseFormula"]) else N
    _noise_of = prob.observable_df["noiseFormula"].astype(str).str.strip()
    if sum(1 for f in set(_noise_of) if f in estimated) > 1:        # one estimated noise parameter per observable (Lucarelli: sd_<gene>): count their points only
        N_EST = int(prob.measurement_df["observableId"].map(_noise_of).isin(estimated).sum())
CONST = 0.5 * N * math.log(2 * math.pi) + 0.5 * N_EST + JAC          # (the priors' own ln(sd sqrt(2 pi)) is not in the objective here)


calls = {"n": 0, "t": 0.0, "retried": 0}          # (defined here: the retry path below may run at the very first evaluation)


def evaluate(pars):
    r = simulate_petab(prob, amici_model=model, solver=solver, problem_parameters=pars, scaled_parameters=False)
    if r[SLLH] is None and args.retry:        # an integration failed (Smith: a Heaviside root, knife-edge in the parameters):
        keep = (solver.get_relative_tolerance(), solver.get_absolute_tolerance())       # retry at looser tolerances, as PyAntiGen's
        for rtol, atol in args.retry:                                                   # analytic_gradient "retry" does
            solver.set_relative_tolerance(rtol)
            solver.set_absolute_tolerance(atol)
            r = simulate_petab(prob, amici_model=model, solver=solver, problem_parameters=pars, scaled_parameters=False)
            if r[SLLH] is not None:
                break
        solver.set_relative_tolerance(keep[0])
        solver.set_absolute_tolerance(keep[1])
        calls["retried"] += 1
    return r


# noise parameters start at their ML value: one per noiseParameters entry of the measurement table
# (llh = -n/2 ln(2 pi sigma^2) - SSE/(2 sigma^2), so SSE follows from the llh at sigma = 1)
start_pars = {**nominal, **start}
# the estimated parameters that are not in the PyAntiGen spec: noise parameters (named in the measurement table), or parameters the model does not use
# (Raimundez: KD_METinh and kdim_MMETinh belong to the MET inhibitor, off in every condition), which stay at their nominal value as free coordinates
_noise_col = prob.measurement_df["noiseParameters"] if "noiseParameters" in prob.measurement_df else None
noise = [p for p in free if p not in names and _noise_col is not None and (_noise_col == p).any()]
_formula_noise = _noise_col is None and sum(1 for f in set(prob.observable_df["noiseFormula"].astype(str).str.strip()) if f in estimated) > 1
if _formula_noise:                          # the noise parameters are the observables' noiseFormulas (several: not Zheng's one `sigma`)
    _noise_of = prob.observable_df["noiseFormula"].astype(str).str.strip()
    noise = [p for p in free if p not in names and (_noise_of == p).any()]


def _noise_rows(table, g):
    """The rows of a measurement- or simulation-like table that noise parameter g scales."""
    if _formula_noise:
        # AMICI's importer flattens observables that differ by condition (y_I_CA -> y_I_CA__u_CA): the reference's table has the plain ids, so look both up (Bertozzi)
        by_id = {**{str(k).split("__")[0]: v for k, v in _noise_of.items()}, **_noise_of.to_dict()}
        return table["observableId"].map(by_id) == g
    return table["noiseParameters"] == g


groups = {p: _noise_rows(prob.measurement_df, p) for p in noise}
for g in noise:
    start_pars[g] = 1.0
r1 = evaluate(start_pars)
sse_total = 2.0 * (-r1[LLH] - 0.5 * N * math.log(2 * math.pi) - JAC)         # all datasets at sigma = 1
if not noise:                                                            # every sigma is declared (Smith): nothing to start
    pass
elif len(noise) == 1:
    start_pars[noise[0]] = math.sqrt(sse_total / N)
else:                                                                    # per-dataset: use the PEtab reference's SSE per group
    from petab2pyantigen.petab_reader import load_petab
    from petab2pyantigen.reference import _transform, simulate_petab as reference_simulate
    sims = reference_simulate(load_petab(str(YAML)), {k: v for k, v in start_pars.items() if k in names})
    for g in noise:
        rows = sims[_noise_rows(sims, g)]
        kinds = rows["observableId"].map(lambda o: str(_trafo.get(o, "lin")) if _trafo is not None else "lin")
        res = [_transform(m, k) - _transform(y, k) for m, y, k in zip(rows["measurement"], rows["simulation"], kinds)]
        start_pars[g] = min(max(math.sqrt(float(np.sum(np.square(res))) / len(rows)), float(pt.loc[g, "lowerBound"])),
                            float(pt.loc[g, "upperBound"]))             # PEtab bounds the noise parameter
print("RESULT start: noise parameters at their ML values:", {g: round(start_pars[g], 4) for g in noise[:3]}, "...")



class _OutOfTime(Exception):
    pass


best = {"f": math.inf, "x": None}


def fun(x):
    if args.wall and time.time() - t0 > args.wall:
        raise _OutOfTime()
    pars = dict(nominal)
    pars.update({n: from_x(n, v) for n, v in zip(free, x)})
    t = time.time()
    r = evaluate(pars)
    calls["t"] += time.time() - t
    calls["n"] += 1
    if r[SLLH] is None:                      # an integration failed (at every tolerance of the retry ladder): say which condition (the likelihood is nan then)
        from amici.sim.sundials.petab.v1 import RDATAS
        bad = [(rd.id, rd.status) for rd in r[RDATAS] if rd.status != 0][:3]
        if not args.fail_value:
            raise RuntimeError(f"AMICI could not integrate (status per condition: {bad}); try --rtol/--atol, a looser pair")
        # As PyAntiGen's engine does: a point that cannot be integrated (Elowitz: CVODE cannot take its first step at some trial points of the line search) is a failed evaluation, scored
        # ``--fail-value`` with a zero gradient, so that L-BFGS-B backs off instead of the whole fit dying.
        calls["failed"] = calls.get("failed", 0) + 1
        print(f"RESULT call {calls['n']}: AMICI could not integrate {bad}: scored {args.fail_value:g}", flush=True)
        return args.fail_value, np.zeros(len(free))
    g = np.array([-r[SLLH][n] * (pars[n] * math.log(10) if is_log[n] else 1.0) for n in free])     # d(-llh)/d x, x = the fitted scale
    nll = -r[LLH]
    if PRIORS:
        pn, pg = prior_value_and_gradient({p: to_x(p, pars[p]) for p in PRIORS})
        nll += pn
        g = g + np.array([pg.get(n, 0.0) for n in free])
    if nll < best["f"]:
        best["f"], best["x"] = nll, np.array(x, dtype=float)
    if calls["n"] % 25 == 0:
        print(f"RESULT progress: {calls['n']} calls, -llh - constant = {nll - CONST:.4f}, {time.time() - t0:.0f} s", flush=True)
    return nll, g


x0 = np.array([to_x(n, start_pars[n]) for n in free])
t0 = time.time()
try:
    res = minimize(fun, x0, jac=True, method="L-BFGS-B", bounds=[(lo[p], hi[p]) for p in free],
                   options={"maxiter": 2000, "maxfun": args.max_evals})
except _OutOfTime:                                                  # the budget is spent: the best point so far is the result
    from scipy.optimize import OptimizeResult
    res = OptimizeResult(x=best["x"], fun=best["f"], success=False, message=f"wall-time budget of {args.wall:g} s spent", nit=0, nfev=calls["n"])
wall = time.time() - t0
print(f"RESULT success={res.success} msg={res.message}")
print(f"RESULT integration failures retried at a looser tolerance: {calls['retried']} of {calls['n']} calls; scored as failed evaluations: {calls.get('failed', 0)}")
print(f"RESULT nit={res.nit} nfev={res.nfev} wall={wall:.1f}s  in simulate_petab={calls['t']:.1f}s ({1000 * calls['t'] / calls['n']:.0f} ms/call)")
print(f"RESULT -llh={res.fun:.4f}  NLL without constant={res.fun - CONST:.4f}")

out = Path(args.out) if args.out else HERE / args.problem / "fits"
out.mkdir(parents=True, exist_ok=True)
label = "direct_amici_lbfgsb" + ("" if args.seed == 1 else f"_seed{args.seed}")
(out / f"{label}.json").write_text(json.dumps({
    "problem": args.problem, "label": label, "route": "PEtab -> AMICI directly / L-BFGS-B", "backend": "amici",
    "method": "L-BFGS-B", "sigma": "estimated jointly (PEtab parameters)", "exact_derivatives": True, "seed": args.seed,
    "params": {n: float(from_x(n, v)) for n, v in zip(free, res.x)},
    "objective": float(res.fun - CONST), "success": bool(res.success), "message": str(res.message),
    "nfev": int(res.nfev), "nit": int(res.nit), "wall_s": round(wall, 1),
    "platform": platform.platform(), "python": platform.python_version(),
    "note": "objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters)"
            + ("; PEtab's objective priors added (AMICI's llh has none)" if PRIORS else "")
            + (f"; solver rtol {args.rtol}, atol {args.atol}, retry {args.retry}" if args.rtol or args.atol else ""),
}, indent=1), encoding="utf-8")
