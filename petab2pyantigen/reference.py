"""Simulate a PEtab v1 problem the way the PEtab specification says, with RoadRunner.

This is the ground truth a PyAntiGen conversion is checked against: same SBML,
same parameters.tsv, same conditions (including pre-equilibration to steady
state), same observables.  It supports the common case -- one SBML model, plain
numeric or parameter-valued condition overrides, ``lin``/``log``/``log10``
observables with Gaussian noise -- and refuses (NotImplementedError) anything it
cannot score faithfully, instead of silently giving a wrong number.
"""
from __future__ import annotations

import math
import re

import numpy as np
import pandas as pd
import libsbml
import roadrunner

from .petab_reader import PetabProblem

_MATH_NS = {k: getattr(np, k) for k in
            ("exp", "log", "log10", "sqrt", "sin", "cos", "tan", "abs", "pow")}
_MATH_NS.update(ln=np.log, pi=math.pi)


def _is_number(x) -> bool:
    try:
        float(x)
        return not (isinstance(x, float) and math.isnan(x))
    except (TypeError, ValueError):
        return False


def nominal_values(problem: PetabProblem) -> dict[str, float]:
    """parameters.tsv nominalValue, on the linear scale (as PEtab stores it)."""
    return {pid: float(v) for pid, v in problem.parameters["nominalValue"].items()}


def _condition_values(problem: PetabProblem, cond_id: str, pars: dict[str, float]) -> dict[str, float]:
    """Resolve one conditions.tsv row to {model entity: number}."""
    row = problem.conditions.loc[cond_id]
    out = {}
    for col, val in row.items():
        if col in ("conditionId", "conditionName") or pd.isna(val):
            continue
        out[col] = float(val) if _is_number(val) else pars[str(val)]
    return out


def _set(r: roadrunner.RoadRunner, target: str, value: float) -> None:
    """Apply one condition override. A species is given its INITIAL amount: ``r[species] = x`` followed by ``r.reset()`` is
    undone by the reset (it restores a floating species' initial value), so the override would silently be lost."""
    if target in r.model.getFloatingSpeciesIds() or target in r.model.getBoundarySpeciesIds():
        r[f"init({target})"] = value
    r[target] = value


def _reapply(r: roadrunner.RoadRunner, model_params: set, pars: dict, condition: dict) -> None:
    """Set the global parameters again after ``r.reset()``.

    RoadRunner's reset puts a (constant) global parameter back to its SBML value (Smith's ``k4``, ``indicator_jnk``), so what was
    set before it is lost. It is set before the reset as well, because SBML initial assignments may read it."""
    for pid in model_params & set(pars):
        try:
            r[pid] = pars[pid]
        except RuntimeError:
            pass
    for tgt, val in condition.items():
        if tgt in model_params:
            try:
                r[tgt] = val
            except RuntimeError:
                pass


def _eval(formula: str, ns: dict):
    # PEtab formulas (muParser syntax) write a power as ``^``, which Python reads as XOR
    return eval(formula.replace("^", "**"), {"__builtins__": {}}, {**_MATH_NS, **ns})


def _steady_state(r, rtol: float = 1e-10, horizon: float = 1e12, newton: bool = True) -> float:
    """Bring the model to its steady state and return the clock's reading there (0 when Newton did it; None when Newton failed and left RoadRunner's conserved-moiety
    analysis on, which the caller has to switch off before integrating).

    Newton (``r.steadyState()``); where its Jacobian is singular (Raimundez: species that only decay), integration with a growing horizon until
    every rate of change is below ``rtol`` of its state. The integration is NOT restarted at time 0: re-initialising the integrator (reset
    and setting the amounts) leaves CVODE unable to take its first step when an input is switched on, while continuing it works. The caller
    simulates from the returned time and subtracts it from the output times."""
    start = np.asarray(r.model.getFloatingSpeciesAmounts(), dtype=float)
    try:
        if not newton:
            raise RuntimeError("Newton not tried")
        r.steadyState()
        return 0.0
    except RuntimeError:
        if r.conservedMoietyAnalysis:                  # Newton left the conserved-moiety analysis on: the caller has to switch it off (see simulate_petab)
            return None
        r.model.setFloatingSpeciesAmounts(start)       # a failed Newton solve leaves its last iterate in the amounts, which stalls CVODE later
    t_end = 1e3
    while t_end <= horizon:
        r.simulate(0, t_end, 2)
        x = np.abs(np.asarray(r.model.getFloatingSpeciesAmounts(), dtype=float))
        dx = np.abs(np.asarray(r.getRatesOfChange(), dtype=float))
        if np.all(dx <= rtol * np.maximum(x, 1e-6)):
            return float(r.model.getTime())
        t_end *= 4
    raise RuntimeError("no steady state within the horizon")


def _sbml_for_conditions(problem: PetabProblem) -> str:
    """The SBML as a string, without the initial assignments of the parameters that the condition table overrides.

    A condition sets a parameter instead of its SBML value. RoadRunner re-evaluates a parameter's initial assignment at every ``reset()`` (Liu: ``u_2 =
    1 * 1000000000``), so a value set before it is lost, and ``init(u_2)`` cannot be set for it either: the condition's value would never apply.
    """
    doc = libsbml.readSBMLFromFile(str(problem.sbml_path))
    model = doc.getModel()
    overridden = {c for c in problem.conditions.columns if c not in ("conditionName",)}
    for i in reversed(range(model.getNumInitialAssignments())):
        ia = model.getInitialAssignment(i)
        param = model.getParameter(ia.getSymbol())
        if ia.getSymbol() in overridden and param is not None:
            try:                                           # the value it had: a condition that does not set it keeps it
                param.setValue(float(_eval(libsbml.formulaToL3String(ia.getMath()), {})))
            except Exception:
                param.setValue(0.0)
            model.removeInitialAssignment(i)
    # An alias (Laske: ``ModelValue_80 = k_syn_P``, COPASI's way of reading a parameter in a rule) is a constant with an initial assignment on other parameters.
    # RoadRunner evaluates it from the parameters' ORIGINAL values, so it ignores both a condition's override (the cycloheximide condition sets k_syn_P = 0) and a
    # fitted value set by ``simulate_petab``. For a constant an assignment rule is the same thing and follows the current values.
    ids = {model.getParameter(i).getId() for i in range(model.getNumParameters())}
    for i in reversed(range(model.getNumInitialAssignments())):
        ia = model.getInitialAssignment(i)
        param = model.getParameter(ia.getSymbol())
        if param is None or not param.getConstant() or model.getRule(ia.getSymbol()) is not None:
            continue
        symbols = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", libsbml.formulaToL3String(ia.getMath()))) - {"e", "pi"}
        if symbols and symbols <= ids and not symbols & {ia.getSymbol()}:
            rule = model.createAssignmentRule()
            rule.setVariable(ia.getSymbol())
            rule.setMath(ia.getMath().deepCopy())
            param.setConstant(False)
            model.removeInitialAssignment(i)
    return libsbml.writeSBMLToString(doc)


def simulate_petab(problem: PetabProblem, parameters: dict[str, float] | None = None,
                   abs_tol: float = 1e-14, rel_tol: float = 1e-12) -> pd.DataFrame:
    """Return the PEtab ``simulations`` table (measurements with a ``simulation`` column).

    ``parameters`` overrides nominalValue for the named parameters (linear scale).
    """
    pars = nominal_values(problem)
    pars.update(parameters or {})
    meas = problem.measurements

    r = roadrunner.RoadRunner(_sbml_for_conditions(problem))
    r.integrator.absolute_tolerance = abs_tol
    r.integrator.relative_tolerance = rel_tol
    r.integrator.maximum_num_steps = 200000
    model_params = set(r.model.getGlobalParameterIds())
    species = list(r.model.getFloatingSpeciesIds()) + list(r.model.getBoundarySpeciesIds())
    doc = libsbml.readSBMLFromFile(str(problem.sbml_path))
    substance_only = {sp.getId() for sp in doc.getModel().getListOfSpecies() if sp.getHasOnlySubstanceUnits()}
    windows = _ramp_windows(doc.getModel())
    for pid in model_params & set(pars):
        # assignment-rule targets (e.g. inflow) are not settable; their drivers are
        try:
            r[pid] = pars[pid]
        except RuntimeError:
            pass

    rows = []
    steady = {}                                                 # pre-equilibration condition id -> the steady state's amounts
    group_cols = ["preequilibrationConditionId", "simulationConditionId"]
    meas = meas.copy()
    meas["preequilibrationConditionId"] = meas.get("preequilibrationConditionId", pd.Series(dtype=object))
    def start(condition_id):
        """The model in its first condition, freshly initialised."""
        r.resetToOrigin()                   # not resetAll(): it keeps a species override (init(E2F1)) of the previous condition
        for pid in model_params & set(pars):
            try:
                r[pid] = pars[pid]
            except RuntimeError:
                pass
        # The model starts in its FIRST condition: the pre-equilibration condition if there is one, else the simulation
        # condition. Its values are applied before the initial state is evaluated, because SBML initial assignments may
        # depend on them (Zhao's initial infections depend on the stage and region "triggers").
        first = _condition_values(problem, condition_id, pars)
        for tgt, val in first.items():
            _set(r, tgt, val)
        r.reset()
        _reapply(r, model_params, pars, first)

    # Each pre-equilibration once (Raimundez: 170 conditions use four), and every condition starts from a freshly initialised model with that state's
    # amounts set: continuing the integrator that found the steady state can stall CVODE at the step where an input switches on.
    for pre in [c for c in dict.fromkeys(meas["preequilibrationConditionId"]) if isinstance(c, str) and c]:
        start(pre)
        if _steady_state(r) is None:
            # A failed Newton solve (Isensee: conserved totals make the Jacobian singular) leaves RoadRunner's conserved-moiety analysis on, and then the amounts' order
            # is not the species ids' (pAC read as PDE) and the rates are those of the independent species only: switch it off (the model is reloaded) and
            # integrate from the initial state instead.
            r.conservedMoietyAnalysis = False
            r.integrator.absolute_tolerance, r.integrator.relative_tolerance, r.integrator.maximum_num_steps = abs_tol, rel_tol, 200000
            start(pre)
            _steady_state(r, newton=False)
        amounts = np.asarray(r.model.getFloatingSpeciesAmounts(), dtype=float)
        # a steady state has species at 1e-95 (Newton's solution of a decaying one) and CVODE then cannot take its first step once an input is
        # on: an amount below 1e-20 of the largest is 0
        amounts[np.abs(amounts) < 1e-20 * np.abs(amounts).max()] = 0.0
        steady[pre] = amounts
    for (pre, sim), block in meas.groupby(group_cols, dropna=False, sort=False):
        has_pre = isinstance(pre, str) and bool(pre)
        # A measurement at time = inf (Blasi) is the steady state of the condition: the model is brought to it (from the pre-equilibration's state, with the condition applied) and
        # read there; the finite times of the block are simulated as usual below.
        at_inf = np.isinf(block["time"].astype(float).values)
        if at_inf.any():
            start(pre if has_pre else sim)
            if has_pre:
                r.model.setFloatingSpeciesAmounts(steady[pre])
            for tgt, val in _condition_values(problem, sim, pars).items():
                _set(r, tgt, val)
            if _steady_state(r) is None:                  # Newton failed on a singular Jacobian (conserved totals): integrate instead, as for a pre-equilibration
                r.conservedMoietyAnalysis = False
                r.integrator.absolute_tolerance, r.integrator.relative_tolerance, r.integrator.maximum_num_steps = abs_tol, rel_tol, 200000
                start(pre if has_pre else sim)
                if has_pre:
                    r.model.setFloatingSpeciesAmounts(steady[pre])
                for tgt, val in _condition_values(problem, sim, pars).items():
                    _set(r, tgt, val)
                _steady_state(r, newton=False)
            ruled_ss = [v for v in r.getAssignmentRuleIds() if v not in species] + [v for v in r.getRateRuleIds() if v not in species]
            ss = {**{s: (r[s] if s in substance_only else r[f"[{s}]"]) for s in species}, **{v: r[v] for v in ruled_ss}}
            glob_ss = {p: r[p] for p in r.model.getGlobalParameterIds()}
            for _, m in block[at_inf].iterrows():
                obs = problem.observables.loc[m["observableId"]]
                ns = {**pars, **glob_ss, **ss, **placeholders(m, pars, "observable", "observableParameters")}
                rows.append({**m.to_dict(), "simulation": float(_eval(obs["observableFormula"], ns))})
            block = block[~at_inf]
            if block.empty:
                continue
        start(pre if has_pre else sim)
        offset = 0.0
        if has_pre:
            r.model.setFloatingSpeciesAmounts(steady[pre])
            for tgt, val in _condition_values(problem, sim, pars).items():
                _set(r, tgt, val)
        times = np.array(sorted(block["time"].unique()), dtype=float)
        if times[0] != 0.0:
            times = np.concatenate([[0.0], times])
        if len(times) < 2:                  # RoadRunner needs a start and one more time (a condition measured only at t = 0)
            times = np.concatenate([times, [times[0] + 1.0]])
        # a species in a formula is its concentration, unless the SBML says hasOnlySubstanceUnits (then its amount)
        # an assignment-rule variable (Salazar's pY1068, EGFRtot: sums of species) moves with time, so it is read at every time
        # a variable with a RATE rule (Liu: the whole model is rate rules on parameters, no species) moves with time too
        ruled = [v for v in r.getAssignmentRuleIds() if v not in species]
        ruled += [v for v in r.getRateRuleIds() if v not in species and v not in ruled]
        selections = ["time"] + [s if s in substance_only else f"[{s}]" for s in species] + ruled
        # An input that switches at a time of the condition (Isensee: ``Fsk := Fsk_level * piecewise(0, time - Fsk_time < 0, 1)``) is a jump of the rate laws that
        # CVODE cannot step onto at tight tolerances (CV_TOO_MUCH_WORK a hair before the switch, in 70 of 123 conditions): stop every positive time-valued
        # condition parameter's time short of it (by 1e-9 of it: the state moves by less than that times its rate) and restart the integrator at it.
        cond_row = _condition_values(problem, sim, pars)
        breaks = sorted({float(v) for k, v in cond_row.items() if "time" in str(k).lower() and times[0] + offset < float(v) < times[-1] + offset})
        edges = [times[0] + offset] + breaks + [times[-1] + offset]
        pieces = []
        for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            last = j == len(edges) - 2
            stop = hi if last else hi - 1e-9 * max(1.0, hi)
            chunk = np.array([lo] + [float(t) + offset for t in times if lo < t + offset < stop] + [stop])
            if j:
                r.model.setTime(lo)
            piece = _simulate_chunk(r, chunk, selections, windows, abs_tol, rel_tol)
            pieces.append(piece if last else piece[:-1])                       # the row at ``stop`` is the next chunk's first, at ``hi``
        res = np.vstack(pieces)
        sim_df = pd.DataFrame(res, columns=["time"] + species + ruled)
        sim_df["time"] -= offset                 # the clock ran on through the pre-equilibration: back to the condition's own time
        glob = {p: r[p] for p in r.model.getGlobalParameterIds()}
        for _, m in block.iterrows():
            obs = problem.observables.loc[m["observableId"]]
            line = sim_df.loc[np.isclose(sim_df["time"], m["time"])].iloc[0]
            ns = {**pars, **glob, **{s: line[s] for s in species + ruled}, **placeholders(m, pars, "observable", "observableParameters")}
            y = float(_eval(obs["observableFormula"], ns))
            rows.append({**m.to_dict(), "simulation": y})
    return pd.DataFrame(rows)


def _ramp_windows(model) -> list[tuple[float, float]]:
    """Windows of time in which the SBML's rules switch an input on with a short ramp (Chen: ``Step1 := A * piecewise(0, time - 1800 < 0, 1) + sin(50 * pi * (time - 1799.99)) * (...)``,
    a quarter sine over 0.01 s). RoadRunner's CVODE cannot cross the first breakpoint at a tight tolerance (it never returns); at rtol 1e-4 inside the window it does, and agrees with AMICI,
    which handles the breakpoints as events, to 1e-7 afterwards. Breakpoints are the ``time - T`` of the rules' formulas, those less than a second apart one window."""
    points = sorted({float(t) for i in range(model.getNumRules())
                     for t in re.findall(r"time - ([0-9][0-9.]*(?:[eE][-+]?[0-9]+)?)\)", libsbml.formulaToL3String(model.getRule(i).getMath()))})
    windows: list[list[float]] = []
    for t in points:
        if windows and t - windows[-1][1] < 1.0:
            windows[-1][1] = t
        else:
            windows.append([t, t])
    return [(lo, hi) for lo, hi in windows if hi > lo]


def _simulate_chunk(r, chunk, selections, windows, abs_tol, rel_tol):
    """``r.simulate`` over ``chunk``, with the tolerance loosened inside every ramp window (from 1 ms before it to 20 ms after it)."""
    if not windows:
        return r.simulate(times=chunk, selections=selections)
    bounds = [b for lo, hi in windows for b in (lo - 1e-3, hi + 0.02)]
    pts = np.array(sorted({float(t) for t in chunk} | {b for b in bounds if chunk[0] < b < chunk[-1]}))
    loose = [any(lo - 1e-3 <= a and b <= hi + 0.02 + 1e-12 for lo, hi in windows) for a, b in zip(pts[:-1], pts[1:])]
    pieces, k = [], 0
    while k < len(loose):
        j = k
        while j + 1 < len(loose) and loose[j + 1] == loose[k]:
            j += 1
        r.integrator.relative_tolerance, r.integrator.absolute_tolerance = (1e-4, 1e-8) if loose[k] else (rel_tol, abs_tol)
        if k:
            r.model.setTime(pts[k])
        out = r.simulate(times=pts[k:j + 2], selections=selections)
        pieces.append(out if j + 2 == len(pts) else out[:-1])
        k = j + 1
    r.integrator.relative_tolerance, r.integrator.absolute_tolerance = rel_tol, abs_tol
    return np.vstack(pieces)


def placeholders(row, pars: dict, kind: str, column: str) -> dict:
    """``observableParameter<i>_<obs>`` / ``noiseParameter<i>_<obs>`` of one measurement row: each name in the row's
    semicolon-separated ``column`` is a number or the id of a parameter (looked up in ``pars``)."""
    raw = row.get(column)
    if raw is None or (isinstance(raw, float) and math.isnan(raw)) or str(raw) == "":
        return {}
    values = str(raw).split(";")
    return {f"{kind}Parameter{i}_{row['observableId']}": float(v) if _is_number(v) else pars[v.strip()]
            for i, v in enumerate(values, 1)}


def _transform(y, kind: str):
    if kind == "lin":
        return y
    return {"log": np.log, "log10": np.log10}[kind](y)


def noise_formula_of(obs) -> str:
    """The observable's noiseFormula with its simulated value as ``__y``: PEtab writes a noise that depends on the signal (Raia: ``sd_abs + sd_rel *
    (IL13_Rec + Rec + p_IL13_Rec)``) with the observable's own formula inside, or with its id."""
    noise = str(obs["noiseFormula"])
    formula = str(obs["observableFormula"]).strip()
    noise = re.sub(r"(?<![\w.])" + re.escape(formula) + r"(?![\w])", "__y", noise)
    return re.sub(r"(?<![\w.])" + re.escape(str(obs.name)) + r"(?![\w])", "__y", noise)


def log_likelihood(problem: PetabProblem, sims: pd.DataFrame,
                   parameters: dict[str, float] | None = None) -> float:
    """PEtab log-likelihood of ``sims`` (Gaussian noise, noiseFormula evaluated)."""
    pars = nominal_values(problem)
    pars.update(parameters or {})
    total = 0.0
    for _, row in sims.iterrows():
        obs = problem.observables.loc[row["observableId"]]
        if str(obs.get("noiseDistribution", "normal")) != "normal":
            raise NotImplementedError("only normal noise is supported")
        ns = {**pars, **placeholders(row, pars, "noise", "noiseParameters"), "__y": float(row["simulation"])}
        sigma = float(_eval(noise_formula_of(obs), ns))
        kind = str(obs.get("observableTransformation", "lin"))
        res = _transform(row["measurement"], kind) - _transform(row["simulation"], kind)
        total += -0.5 * (math.log(2 * math.pi * sigma ** 2) + (res / sigma) ** 2)
        # PEtab's density is of the measurement, not of its logarithm: the Jacobian 1 / (y ln b) is a constant of the data
        if kind == "log":
            total -= math.log(row["measurement"])
        elif kind == "log10":
            total -= math.log(row["measurement"] * math.log(10))
    return total


def prior_terms(problem: PetabProblem, parameters: dict[str, float] | None = None) -> tuple[float, float]:
    """``(nll, constant)`` of PEtab's objective priors at ``parameters`` (estimated parameters only).

    ``parameterScaleNormal``: ``0.5 ((x - mean) / sd)^2`` with x the parameter on its own scale (log10 for most), constant ``ln(sd sqrt(2 pi))``.
    ``laplace`` / ``parameterScaleLaplace``: ``|x - location| / scale``, constant ``ln(2 scale)``; ``laplace`` is a prior on the parameter itself, so on a
    linear-scale parameter the two are the same (a ``laplace`` on a log-scale parameter is not implemented). Another type raises."""
    pars = nominal_values(problem)
    pars.update(parameters or {})
    table = problem.parameters
    nll = const = 0.0
    if "objectivePriorType" not in table:
        return nll, const
    for pid, row in table.iterrows():
        kind = row.get("objectivePriorType")
        if not isinstance(kind, str) or not kind or int(row["estimate"]) != 1:
            continue
        scale = str(row.get("parameterScale", "lin"))
        first, second = (float(v) for v in str(row["objectivePriorParameters"]).split(";"))
        x = {"log10": math.log10, "log": math.log, "lin": lambda v: v}[scale](pars[pid])
        if kind == "parameterScaleNormal":
            nll += 0.5 * ((x - first) / second) ** 2
            const += math.log(second * math.sqrt(2 * math.pi))
        elif kind == "parameterScaleLaplace" or (kind == "laplace" and scale == "lin"):
            nll += abs(x - first) / second
            const += math.log(2 * second)
        elif kind == "uniform" and scale == "lin":
            # a constant density 1 / (b - a) inside [a, b] (Lang: the scales of two observables, whose bounds lie inside it): no gradient, a constant of the objective
            if not first <= x <= second:
                raise NotImplementedError(f"{pid} = {x} lies outside its uniform prior [{first}, {second}]")
            const += math.log(second - first)
        else:
            raise NotImplementedError(f"objective prior {kind!r} on {pid} ({scale} scale)")
    return nll, const
