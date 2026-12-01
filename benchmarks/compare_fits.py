"""Compare the routes that fit a converted problem: PyAntiGen on RoadRunner / AMICI, and PEtab straight through AMICI.

    python benchmarks/compare_fits.py --problem Zhao_QuantBiol2020 [--petab <dir with problem.yaml>]

Reads benchmarks/<problem>/fits/*.json (written by fit_problem.py and amici_direct.py) and scores every fitted parameter
vector with ONE objective, PEtab's own: the problem simulated from the SBML and tables by RoadRunner (with its
pre-equilibration, if it has one: petab2pyantigen.reference), each noise parameter at its maximum-likelihood value.  So the
routes are compared on the same footing whatever engine produced them, and a route that reports a flattering number of its
own cannot hide.

Writes benchmarks/<problem>/COMPARISON.md and comparison.png.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))

from petab2pyantigen.petab_reader import load_petab                          # noqa: E402
from petab2pyantigen.reference import (_eval, _is_number, _transform, log_likelihood, nominal_values, noise_formula_of,   # noqa: E402
                                        placeholders, prior_terms, simulate_petab)

def _model_parameter_ids(problem) -> set:
    """The parameter ids of the SBML model."""
    import libsbml
    doc = libsbml.readSBMLFromFile(str(problem.sbml_path))
    model = doc.getModel()
    return {model.getParameter(i).getId() for i in range(model.getNumParameters())}


def _noise_ids(problem) -> set:
    """Every parameter id the measurement table names in ``noiseParameters``, and ``sigma``: a noise parameter of that name that the table does not list (Zheng:
    ``noiseFormula = sigma``). Not when the model has a parameter called ``sigma`` of its own (Okuonghae: the rate at which the exposed become infectious), which
    is then an ordinary parameter: treating it as noise would simulate with its nominal value whatever the fit says."""
    col = problem.measurements.get("noiseParameters")
    listed = set() if col is None else {p.strip() for v in col.dropna().unique() for p in str(v).split(";") if p.strip() and not _is_number(p.strip())}
    # a noiseFormula that is one parameter of the PEtab table (Lucarelli: sd_Bmp4_nExpID100, one per observable)
    in_formula = {str(f).strip() for f in problem.observables["noiseFormula"] if str(f).strip() in problem.parameters.index} - _model_parameter_ids(problem)
    return listed | in_formula | ({"sigma"} - _model_parameter_ids(problem))


def known_sigmas(problem) -> dict:
    """{noiseParameters string: sigma} for the groups whose noise parameter is NOT estimated (estimate = 0 in the
    parameter table): PEtab holds them at their nominal value, so they are declared sigmas, not maximum-likelihood ones."""
    out = {}
    col = problem.measurements.get("noiseParameters")
    if col is None:
        return out
    table = problem.parameters
    for v in col.dropna().unique():
        parts = [p.strip() for p in str(v).split(";")]
        if len(parts) == 1 and parts[0] in table.index and int(table.loc[parts[0], "estimate"]) == 0:
            out[str(v)] = float(table.loc[parts[0], "nominalValue"])
    return out


def _noise_uses_parameters(problem, obs) -> bool:
    """Whether an observable's noiseFormula is a formula of estimated parameters of the table (Isensee: ``noiseParameter1_pRII_Microscopy * s_pRII_global * rho_pRII_Microscopy``),
    not a single parameter (Lucarelli: ``sd_Bmp4_nExpID100``, which the score profiles out) and not one placeholder (Laske: ``13.03 * noiseParameter1_IntNucOffset``); two or more placeholders
    (Fiedler: ``noiseParameter1 * noiseParameter2``) are parameters multiplied, estimated together."""
    formula = str(obs["noiseFormula"]).strip()
    if formula in problem.parameters.index:
        return False
    if len(set(re.findall(r"noiseParameter\d+", formula))) >= 2:          # Fiedler: noiseParameter1 * noiseParameter2, a gel's scale and a sigma, both estimated
        return True
    ids = {i for i in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", formula) if not i.startswith("noiseParameter")}
    estimated = set(problem.parameters.index[problem.parameters["estimate"] == 1])
    return bool(ids & estimated)


def signal_noise(problem) -> bool:
    """Whether a noiseFormula contains the signal (Raia: ``sd_abs + sd_rel * y``) or estimated parameters other than as the whole formula (Isensee: a product of three). Its
    noise parameters are then fitted with the rest, not profiled out."""
    return any("__y" in noise_formula_of(o) or _noise_uses_parameters(problem, o) for _, o in problem.observables.iterrows())


def profiled_noise(problem) -> set:
    """In a problem whose noise is a formula of estimated parameters for some observables (Bachmann: ``sd_STAT5_au + sd_pSTAT5_socs3oe``), the estimated noise parameters that are the WHOLE noise of the rows
    that use them and that no such formula uses: PEtab's shared sigma per observable group, which the engine profiles out (the others are fitted with the rest). Empty when every noise is a formula
    (Fiedler, Isensee)."""
    meas, table = problem.measurements, problem.parameters
    if "noiseParameters" not in meas:
        return set()
    declared_obs = {o for o, row in problem.observables.iterrows() if "__y" in noise_formula_of(row) or _noise_uses_parameters(problem, row)}
    if not declared_obs:
        return set()
    used_by_formulas, whole = set(), {}
    for o, v in zip(meas["observableId"], meas["noiseParameters"]):
        ids = [] if pd.isna(v) else [q.strip() for q in str(v).split(";") if q.strip() and not _is_number(q.strip())]
        if o in declared_obs:
            used_by_formulas.update(ids)
        elif len(ids) == 1 and str(v).strip() == ids[0]:
            whole[ids[0]] = True
        else:
            used_by_formulas.update(ids)
    return {p for p in whole if p not in used_by_formulas and p in table.index and int(table.loc[p, "estimate"]) == 1}


def noise_names(problem) -> set:
    """The ESTIMATED noise parameters: they are not model parameters, and the score puts each at its ML value (none when the noise depends on the
    signal: they are fitted parameters then, see :func:`signal_noise`)."""
    if signal_noise(problem):
        return profiled_noise(problem)
    return _noise_ids(problem) - set(known_sigmas(problem)) | ({"sigma"} if "sigma" in _noise_ids(problem) else set())


def _noise_multipliers(problem, sims) -> list:
    """The constant a noiseFormula multiplies its noise parameter by (Laske: ``13.03 * noiseParameter1_IntNucOffset``): the formula with every noise parameter at 1.
    1 where the formula is the parameter alone or has none."""
    pars = nominal_values(problem)
    out = []
    for _, row in sims.iterrows():
        obs = problem.observables.loc[row["observableId"]]
        if "noiseParameter" not in str(obs["noiseFormula"]):
            out.append(1.0)
            continue
        ns = {**pars, **{k: 1.0 for k in placeholders(row, pars, "noise", "noiseParameters")}, "__y": float(row["simulation"])}
        out.append(float(_eval(noise_formula_of(obs), ns)))
    return out


def carries_noise(problem, params: dict) -> bool:
    """Whether a fit's parameters include estimated noise parameters (Laske: fitted jointly with the rest): its objective is then PEtab's full likelihood."""
    return bool((noise_names(problem) - {"sigma"}) & set(params))


def score(problem, params: dict, bounded: bool = True, joint: bool = False) -> dict:
    """PEtab reference objective at ``params``: SSE, ML sigma, NLL in the engine's convention and as -log L.

    Measurements that share a noise parameter share a sigma, taken at its maximum-likelihood value (Zheng: one for all 60
    points; Zhao: one per dataset); a noise parameter PEtab does not estimate (Weber's total-protein observables) keeps its
    nominal value. NLL is ``sum_g (n_g/2) ln(SSE_g/n_g)`` over the estimated groups plus ``n ln sigma + SSE/(2 sigma^2)`` over
    the declared ones: the engine's concentrated NLL. -log L adds the constants (``N/2 ln 2 pi`` plus ``N/2`` for each
    estimated group's points).

    An estimated noise parameter has PEtab's bounds: where its maximum-likelihood value lies outside them it sits on the bound
    (``sigma_at_bound`` names it); ``bounded=False`` leaves it profiled, which is what the engine does.
    """
    if signal_noise(problem):
        prof = profiled_noise(problem)
        if prof and joint:
            return _score_signal_noise(problem, params, noise_kind="joint")
        return _score_mixed(problem, params, prof, bounded) if prof else _score_signal_noise(problem, params)
    if joint:                                   # the fit carries its noise parameters (see carries_noise): PEtab's full likelihood, estimated jointly
        return _score_signal_noise(problem, params, noise_kind="joint")
    noise = noise_names(problem)
    known = known_sigmas(problem)
    sims = simulate_petab(problem, {k: v for k, v in params.items() if k not in noise})
    # a measurement table without noiseParameters: the noise is in the observable's noiseFormula, a parameter (shared by the observable's rows) or a number
    key = (sims["noiseParameters"].astype(str) if "noiseParameters" in sims
           else sims["observableId"].map(lambda o: str(problem.observables.loc[o, "noiseFormula"]).strip()))
    # a number in the noiseParameters column (SalazarCavazos: 0.67, 0.69, ...) is a sigma declared for that measurement alone
    for idx, v in key.items():
        if v != "nan" and _is_number(v):
            key.loc[idx] = f"point={idx}"
            known[f"point={idx}"] = float(v)
    # an observable whose noiseFormula is a number (Smith: 1.0 everywhere) has a declared sigma, not a profiled one
    for obs, formula in problem.observables["noiseFormula"].items():
        if _is_number(formula):
            key = key.where(sims["observableId"] != obs, f"constant={float(formula)}")
            known[f"constant={float(formula)}"] = float(formula)
    # observables measured on a log scale (Schwen: log10) are compared there: residuals of the transformed values
    kind = sims["observableId"].map(lambda o: str(problem.observables.loc[o].get("observableTransformation", "lin")))
    mult = np.array(_noise_multipliers(problem, sims))                          # sigma_i = mult_i * (the noise parameter): residuals in units of mult_i
    sims = sims.assign(res=[(_transform(m, k) - _transform(y, k)) / c for m, y, k, c in zip(sims["measurement"], sims["simulation"], kind, mult)],
                       ln_mult=np.log(mult),
                       jac=[(math.log(m) if k == "log" else math.log(m * math.log(10)) if k == "log10" else 0.0)
                            for m, k in zip(sims["measurement"], kind)])
    table = problem.parameters
    nll, sse_total, sigmas, clipped = 0.0, 0.0, [], []
    for g, rows in sims.groupby(key):
        sse = float((rows["res"] ** 2).sum())
        n = len(rows)
        if g in known:                          # declared sigma: the plain Gaussian term, n ln(sigma) + SSE / (2 sigma^2)
            sg = known[g]
            nll += n * math.log(sg) + sse / (2 * sg * sg) + float(rows["ln_mult"].sum())
            sigmas.append(sg)
        else:                                   # estimated: profiled out, (n/2) ln(SSE/n), unless PEtab's bounds on it bind
            sg = math.sqrt(sse / n)
            lo, hi = ((float(table.loc[g, "lowerBound"]), float(table.loc[g, "upperBound"])) if g in table.index else (0.0, math.inf))
            if bounded and not lo <= sg <= hi:  # the optimum is outside the box PEtab allows: sigma sits on the bound
                sg = min(max(sg, lo), hi)
                clipped.append(g)
                nll += n * math.log(sg) + sse / (2 * sg * sg) - 0.5 * n + float(rows["ln_mult"].sum())
            else:
                nll += 0.5 * n * math.log(sse / n) + float(rows["ln_mult"].sum())
            sigmas.append(sg)
        sse_total += sse
    prior_nll, prior_const = prior_terms(problem, params)
    nll += prior_nll
    n_all = len(sims)
    return {"sse": sse_total, "sigma_ml": sigmas[0] if len(sigmas) == 1 else float(np.median(sigmas)), "n_sigmas": len(sigmas),
            "nll": nll, "sigma_at_bound": clipped, "prior_nll": prior_nll, "n_estimated": sum(g not in known for g in sims.groupby(key).groups),
            "neg_log_l": nll + 0.5 * n_all * math.log(2 * math.pi) + float(sims["jac"].sum()) + prior_const
            + 0.5 * sum(len(r) for g, r in sims.groupby(key) if g not in known and g not in clipped),
            # what profiling a sigma leaves out of the NLL: a fit that carries its sigmas (noise_model "joint") has the full likelihood, n_g/2 more per estimated group
            "profile_const": 0.5 * sum(len(r) for g, r in sims.groupby(key) if g not in known and g not in clipped)}


def _score_mixed(problem, params: dict, prof: set, bounded: bool = True) -> dict:
    """The score when some noise parameters are profiled (``prof``: each is the whole noise of the rows that use it) and the others are formulas of fitted parameters (Bachmann): the
    profiled groups give ``(n/2) ln(SSE/n)``, every other row ``ln(sigma) + res^2 / (2 sigma^2)`` with its sigma from the formula at ``params``."""
    sims = simulate_petab(problem, {k: v for k, v in params.items() if k not in prof})
    pars = {**nominal_values(problem), **params}
    kind = sims["observableId"].map(lambda o: str(problem.observables.loc[o].get("observableTransformation", "lin")))
    res = np.array([_transform(m, k) - _transform(y, k) for m, y, k in zip(sims["measurement"], sims["simulation"], kind)])
    jac = float(sum(math.log(m) if k == "log" else math.log(m * math.log(10)) if k == "log10" else 0.0 for m, k in zip(sims["measurement"], kind)))
    group = sims["noiseParameters"].astype(str).str.strip()
    table = problem.parameters
    nll, sigmas, clipped, n_profiled = 0.0, [], [], 0
    for g in sorted(prof):
        idx = np.flatnonzero((group == g).values)
        sse, n = float((res[idx] ** 2).sum()), len(idx)
        sg = math.sqrt(sse / n)
        lo, hi = float(table.loc[g, "lowerBound"]), float(table.loc[g, "upperBound"])
        if bounded and not lo <= sg <= hi:
            sg = min(max(sg, lo), hi)
            clipped.append(g)
            nll += n * math.log(sg) + sse / (2 * sg * sg) - 0.5 * n
        else:
            nll += 0.5 * n * math.log(sse / n)
            n_profiled += n
        sigmas.append(sg)
    for i in np.flatnonzero(~group.isin(prof).values):
        row = sims.iloc[i]
        sg = float(_eval(noise_formula_of(problem.observables.loc[row["observableId"]]), {**pars, **placeholders(row, pars, "noise", "noiseParameters"), "__y": float(row["simulation"])}))
        nll += math.log(sg) + res[i] ** 2 / (2 * sg * sg)
        sigmas.append(sg)
    prior_nll, prior_const = prior_terms(problem, params)
    nll += prior_nll
    n_all = len(sims)
    return {"sse": float((res ** 2).sum()), "sigma_ml": float(np.median(sigmas)), "n_sigmas": len(sigmas), "nll": nll, "sigma_at_bound": clipped, "prior_nll": prior_nll,
            "n_estimated": len(prof), "noise_model": "mixed", "profile_const": 0.5 * n_profiled,
            "neg_log_l": nll + 0.5 * n_all * math.log(2 * math.pi) + jac + prior_const + 0.5 * n_profiled}


def _score_signal_noise(problem, params: dict, noise_kind: str = "signal") -> dict:
    """The score when the noise is a formula of the signal and of estimated parameters: PEtab's own log-likelihood at ``params`` (noise parameters
    included), no profiling. ``nll`` is -log L less the Gaussian constant ``N/2 ln 2 pi`` and the log-transform Jacobian, as for the other problems."""
    sims = simulate_petab(problem, params)
    llh = log_likelihood(problem, sims, params)
    kind = sims["observableId"].map(lambda o: str(problem.observables.loc[o].get("observableTransformation", "lin")))
    jac = float(sum(math.log(m) if k == "log" else math.log(m * math.log(10)) if k == "log10" else 0.0 for m, k in zip(sims["measurement"], kind)))
    prior_nll, prior_const = prior_terms(problem, params)
    pars = {**nominal_values(problem), **params}
    sigmas = np.array([float(_eval(noise_formula_of(problem.observables.loc[row["observableId"]]),
                                   {**pars, **placeholders(row, pars, "noise", "noiseParameters"), "__y": float(row["simulation"])}))
                       for _, row in sims.iterrows()])
    n = len(sims)
    return {"sse": float(((sims["measurement"] - sims["simulation"]) ** 2).sum()), "sigma_ml": float(np.median(sigmas)), "n_sigmas": n,
            "nll": -llh - 0.5 * n * math.log(2 * math.pi) - jac + prior_nll, "sigma_at_bound": [], "prior_nll": prior_nll, "n_estimated": 0, "noise_model": noise_kind, "profile_const": 0.0,
            "neg_log_l": -llh + prior_nll + prior_const}


def deriv_note(r: dict) -> str:
    """How the route got its derivatives, when that is not the plain case (records before `derivatives` existed too)."""
    d = r.get("derivatives") or ("chain rule, exact" if r.get("exact_derivatives", True) else "finite differences of the whole loss")
    callable_obs = r.get("observables") == "callable"
    if r["backend"] == "roadrunner" or r["route"].startswith("PEtab"):
        return ""
    if r["method"] == "LM" or callable_obs or "finite" in d:
        return f" ({'callable observables, ' if callable_obs else ''}{d})"
    return ""


def parameter_agreement(fit: dict, nominal: dict, noise: set, linear: frozenset = frozenset()) -> dict:
    """How far, in decades, the fitted parameters are from PEtab's published values (noise parameters excluded; so are those PEtab keeps on a
    linear scale, which can be zero or negative and have no decades, and any parameter that is zero on either side)."""
    names = [k for k in fit["params"] if k not in noise and k not in linear and k in nominal and fit["params"][k] > 0 and nominal[k] > 0]
    d = np.array([abs(math.log10(fit["params"][k]) - math.log10(nominal[k])) for k in names])
    return {"median": float(np.median(d)), "max": float(d.max()), "n_over_0p1": int((d > 0.1).sum()), "n": len(names)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--problem", default="Zheng_PNAS2012")
    ap.add_argument("--petab", default=None, help="PEtab directory (default: the sibling petab-benchmark-problems checkout)")
    args = ap.parse_args(argv)
    out = HERE / args.problem
    petab = args.petab or str(ROOT.parent / "petab-benchmark-problems" / "problems" / args.problem / "v1")

    problem = load_petab(petab)
    nominal = nominal_values(problem)
    noise = noise_names(problem)
    pdf = problem.parameters
    linear = frozenset(pdf.index[pdf["parameterScale"] == "lin"]) if "parameterScale" in pdf else frozenset()
    # A problem whose fitted parameter vectors RoadRunner cannot integrate (Chen: CVODE does not return at the ligand step) is re-scored with AMICI's likelihood of PEtab's own problem instead:
    # benchmarks/<problem>/scores_amici.json, label -> {nll, neg_log_l} in score()'s conventions, written by that problem's scoring script.
    amici_scores = {}
    if (out / "scores_amici.json").exists():
        amici_scores = json.loads((out / "scores_amici.json").read_text(encoding="utf-8"))
    if "published" in amici_scores:
        declared = [float(v) for v in problem.measurements["noiseParameters"]]           # every sigma is a number in its row
        base = {"nll": amici_scores["published"]["nll"], "neg_log_l": amici_scores["published"]["neg_log_l"], "sse": math.nan, "sigma_ml": float(np.median(declared)),
                "n_sigmas": len(declared), "n_estimated": 0}
    else:
        base = score(problem, nominal)
    fits = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "fits").glob("*.json"))]
    if not fits:
        sys.exit(f"no fits in {out / 'fits'}: run fit_problem.py and amici_direct.py first")

    rows = []
    for f in fits:
        try:
            if amici_scores:
                got = amici_scores.get(f["label"], {})
                if got.get("nll") is None:
                    raise RuntimeError("AMICI cannot integrate this parameter vector")
                sc = {"sse": math.nan, "sigma_ml": base["sigma_ml"], "n_sigmas": base["n_sigmas"], "nll": got["nll"], "neg_log_l": got["neg_log_l"], "n_estimated": 0}
            else:
                sc = score(problem, f["params"], joint=carries_noise(problem, f["params"]))
        except RuntimeError:                      # the reference solver cannot integrate this parameter vector (stiff corner of the box)
            sc = {"sse": math.nan, "sigma_ml": math.nan, "n_sigmas": base["n_sigmas"], "nll": math.nan, "neg_log_l": math.nan}
        ag = parameter_agreement(f, nominal, noise, linear)
        # a fit that carries its noise parameters has the full likelihood: the published point is put on that footing (its sigmas at their ML values)
        reference_nll = base["nll"] + (base.get("profile_const", 0.0) if sc.get("noise_model") == "joint" else 0.0)
        rows.append({**f, **sc, "d_nll": sc["nll"] - reference_nll, **{f"ag_{k}": v for k, v in ag.items()},
                     "s_per_eval": f["wall_s"] / max(f["nfev"] or 1, 1)})
    rows.sort(key=lambda r: (r.get("seed", 1), r["wall_s"]))

    several_starts = len({r.get("seed") for r in rows}) > 1          # then say which start each route had
    lines = [
        f"# {args.problem}: the fitting routes compared",
        "",
        "Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; "
        "a route listed with another seed starts from that seed's point, the same for every route with that seed) and "
        "fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, "
        "PEtab's own** (SBML + tables, " + ("AMICI through the PEtab importer: RoadRunner cannot integrate these vectors" if amici_scores else "RoadRunner") + ", each noise parameter at its ML value), so the routes are compared on the "
        "same footing.",
        "",
        f"PEtab's published parameters score NLL = {base['nll']:.4f} (-log L = {base['neg_log_l']:.4f}; "
        + ("the noise is a formula of parameters among the fitted ones (and, in some problems, of the signal), so the NLL is the full per-point Gaussian one: "
           f"{base['n_sigmas']} sigmas, median {base['sigma_ml']:.4g}" if base.get("noise_model") == "signal" else
           f"every sigma declared: {base['n_sigmas']} of them, median {base['sigma_ml']:.6g}" if base["n_estimated"] == 0 else
           f"{base['n_estimated']} noise parameter{'s' if base['n_estimated'] > 1 else ''} at ML, "
           f"{'sigma' if base['n_sigmas'] == 1 else 'median sigma'} = {base['sigma_ml']:.6g}")
        + "). NLL is in the engine's convention, "
        "`(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds "
        "N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.",
        "",
        "| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |",
    ]
    for r in rows:
        lines.append(
            f"| {r['route']}{deriv_note(r)} | seed {r.get('seed', 1)} | {r['sigma']} | "
            f"{'yes' if r['success'] else 'no (' + ('line search failed' if str(r.get('message', '')).startswith('ABNORMAL') else 'budget') + ')'} | {r['nfev']} | {r['wall_s']:.0f} | {r['s_per_eval']:.3f} | "
            + (f"{r['nll']:.4f} | {r['d_nll']:+.4f} | " if not math.isnan(r["nll"]) else
               f"reference solver fails (engine: {r['objective']:.1f}) | | ")
            + f"{r['ag_median']:.3f} / {r['ag_max']:.2f} | {r['ag_n_over_0p1']} of {r['ag_n']} |")
    lines += ["", "Platform / versions: " + "; ".join(sorted({f"{r['platform']}, Python {r['python']}" for r in rows})), ""]
    notes = [r for r in rows if r.get("note")]
    if notes:
        lines += ["Notes: " + " ".join(f"**{r['label']}**: {r['note']}" for r in notes), ""]
    (out / "COMPARISON.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    figure(rows, base, out, args.problem)


def figure(rows, base, out, problem_name):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
    PYANTIGEN, DIRECT = "#2a78d6", "#eb6834"                  # categorical slots 1 and 2 of the reference palette
    several_starts = len({r.get("seed") for r in rows}) > 1
    rows = sorted(rows, key=lambda r: (r.get("seed", 1), r["wall_s"]))
    fig, ax = plt.subplots(figsize=(11.5, 0.62 * len(rows) + 2.3), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    ys = list(range(len(rows)))[::-1]
    top = max(r["wall_s"] for r in rows)
    labels = []
    for y, r in zip(ys, rows):
        direct = r["route"].startswith("PEtab")
        stalled = math.isnan(r["d_nll"])                  # the reference solver cannot simulate the fitted vector
        hatch = None if r["success"] and not stalled else "..." if stalled else "///"
        ax.barh(y, r["wall_s"], height=0.62, color=DIRECT if direct else PYANTIGEN,
                hatch=hatch, edgecolor="white" if hatch else SURFACE, linewidth=0)
        gap = f"{r['d_nll']:+.4f}" if not math.isnan(r["d_nll"]) else f"reference solver fails (engine {r['objective']:.0f})"
        ax.text(r["wall_s"] + top * 0.012, y, f"{r['wall_s']:.0f} s  |  {r['nfev']:,} evals  |  NLL {gap}"
                + ("  (budget)" if not r["success"] else ""),
                va="center", fontsize=9, color=INK)
        short = r["route"].replace("PyAntiGen / ", "PyAntiGen, ").replace("PEtab -> AMICI directly", "PEtab straight to AMICI")
        short = short.replace(" / ", ", ")
        if several_starts:
            short += f" (start {r.get('seed', 1)})"
        note = deriv_note(r).strip(" ()")
        labels.append(short + (f"\n{note}" if note else ""))
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=9, color=INK)
    ax.set_xlim(0, top * 1.62)
    ax.set_xlabel("wall-clock time of the fit (s)", color=MUTED)
    ax.grid(True, axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"{problem_name} from {'perturbed starts' if several_starts else 'one perturbed start'}: time to fit, by route",
                 loc="left", color=INK, fontsize=11.5)
    fig.text(0.01, 0.012, "blue = PyAntiGen, orange = PEtab straight through AMICI with no PyAntiGen. NLL is the PEtab reference "
             "objective of the fitted parameters relative to PEtab's published fit:\n0 = as good, negative = better, positive = worse. "
             "Slashes: stopped at its evaluation budget. Dots: ended where the reference solver cannot simulate the parameters.\n"
             "One start per bar: where the landscape has several optima, routes can end in different ones.", fontsize=8, color=MUTED,
             va="bottom")
    fig.tight_layout(rect=[0, 0.09, 1, 1])
    fig.savefig(out / "comparison.png", dpi=150, facecolor=SURFACE)
    print("wrote", out / "comparison.png")


if __name__ == "__main__":
    main()
