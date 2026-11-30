"""One figure per problem: every route's FINAL fit against the data, one panel per condition (or observable).

    python benchmarks/plot_fits.py --problem Zhao_QuantBiol2020 [--petab <dir with problem.yaml>]

Reads benchmarks/<problem>/fits/*.json (written by fit_problem.py and amici_direct.py) and re-simulates every fitted
parameter vector with ONE simulator, PEtab's own reference (SBML + tables, RoadRunner), on a dense time grid, so the curves
are comparable whatever engine produced them. PEtab's published parameters are drawn too (grey, dashed). The legend carries
each route's NLL from the same reference, so a curve that looks poor can be matched to its number.

Writes benchmarks/<problem>/fits.png.
"""
import argparse
import dataclasses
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
sys.path.insert(0, str(HERE))

from petab2pyantigen.petab_reader import load_petab                          # noqa: E402
from petab2pyantigen.reference import nominal_values, simulate_petab           # noqa: E402
from compare_fits import carries_noise, deriv_note, noise_names, score                                    # noqa: E402

INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
# A route keeps its colour in every problem (colour follows the entity, not its rank): blue / orange as in comparison.png.
# (a route keeps its colour at any start: the seed-2 labels share the colour of the route)
ROUTE_COLOR = {"pyantigen_amici_lbfgsb": "#2a78d6", "pyantigen_amici_lbfgsb_seed2": "#2a78d6",
               "direct_amici_lbfgsb": "#eb6834", "direct_amici_lbfgsb_seed2": "#eb6834",
               "pyantigen_roadrunner_neldermead": "#1baf7a",
               "pyantigen_amici_lm": "#6250d6", "pyantigen_amici_lm_seed2": "#6250d6",
               "pyantigen_amici_lm_finite_difference": "#e87ba4",
               "pyantigen_amici_lm_callable_observable": "#eda100", "pyantigen_amici_lm_callable_finite_difference": "#e34948"}
# the smoothed-switch variant of a route (Smith): the same hue, darker
ROUTE_COLOR.update({"pyantigen_amici_lm_smooth": "#3b2a9e", "pyantigen_amici_lm_smooth_seed2": "#3b2a9e",
                    "pyantigen_amici_lbfgsb_smooth": "#14478a", "pyantigen_amici_lbfgsb_smooth_seed2": "#14478a"})
SPARE = ["#008300", "#52514e", "#8a5a2b"]


def _dense(problem, params: dict, per_unit: float):
    """Reference simulation on a grid finer than the measurements: one row per (condition, observable, time)."""
    m = problem.measurements.copy()
    if "preequilibrationConditionId" not in m:               # a problem without pre-equilibration (Smith)
        m["preequilibrationConditionId"] = np.nan
    extra = []
    # a (condition, observable) measured in several series with their own observable parameters (Fiedler: a gel each, with its own scale) is simulated once per series
    keys = ["preequilibrationConditionId", "simulationConditionId", "observableId"]
    if "observableParameters" in m and (m.groupby(["simulationConditionId", "observableId"])["observableParameters"].nunique() > 1).any():
        keys.append("observableParameters")
    for _key, g in m.groupby(keys, dropna=False, sort=False):
        lo, hi = g["time"].min(), g["time"].max()
        n = int(round((hi - lo) * per_unit)) + 1
        for t in np.linspace(lo, hi, n):
            extra.append({**g.iloc[0].to_dict(), "time": float(t), "measurement": np.nan})
    fine = pd.DataFrame(extra)
    noise = noise_names(problem)
    sims = simulate_petab(dataclasses.replace(problem, measurements=fine), {k: v for k, v in params.items() if k not in noise})
    return sims


def panel_keys(problem):
    """Panels, each a dict ``conds`` (the conditions drawn), ``obs`` (one observable, or None for all of them), ``xmap`` (None: time on
    the x axis; else the x value of each condition) and ``title``.

    One per simulation condition when each condition has one observable (Zhao), one per observable when there is one condition
    (Zheng), one per (condition, observable) otherwise (Weber: observables of very different scales). With many pairs (Smith: 36
    conditions, mostly measured once) one per observable: a time course if the observable has several times in a condition, else
    its value against the condition quantity (a dose) that varies the most among the conditions that measure it."""
    m = problem.measurements
    conds = list(dict.fromkeys(m["simulationConditionId"]))
    pairs = list(dict.fromkeys(zip(m["simulationConditionId"], m["observableId"])))
    if len(conds) > 1 and len(pairs) == len(conds):
        return [{"conds": [c], "obs": None, "xmap": None, "title": c.replace("model1_", "").replace("_", " ")} for c in conds]
    # an observable that is a time course in one condition and a single time in others (SalazarCavazos: 25 nM over 60-300 s, three doses at 300 s)
    # gets two panels, so it is not one panel per (condition, observable)
    per_cond = m.groupby(["observableId", "simulationConditionId"])["time"].nunique()
    mixed = any(len({v > 1 for v in g.values}) > 1 for _o, g in per_cond.groupby(level=0))
    if len(pairs) <= 20 and not mixed:
        panels = []
        for c, o in pairs:
            title = o.replace("observable_", "") if len(conds) == 1 else f"{c.replace('model1_', '')}: {o}"
            series = list(dict.fromkeys(m[(m["simulationConditionId"] == c) & (m["observableId"] == o)].get("observableParameters", pd.Series(dtype=object)).dropna()))
            if len(series) > 1:                                  # Fiedler: four gels, each with its own scale, in one condition and readout: a panel each
                panels += [{"conds": [c], "obs": o, "xmap": None, "series": s_, "title": f"{title} ({str(s_).split('_', 2)[-1]})"} for s_ in series]
            else:
                panels.append({"conds": [c], "obs": o, "xmap": None, "title": title})
        return panels
    out = []
    # one observable measured in several series that differ in their observable parameters (Schwen's four ELISA series, each with its own
    # offset, scale and saturation constant): one panel per series
    keys = ["observableId"]
    if "observableParameters" in m and (m.groupby("observableId")["observableParameters"].nunique() > 1).any():
        keys.append("observableParameters")
    for key, g in m.groupby(keys, sort=False):
        obs, series = (key[0], key[1]) if len(keys) == 2 else (key[0] if isinstance(key, tuple) else key, None)
        used = list(dict.fromkeys(g["simulationConditionId"]))
        suffix = ""
        if series is not None and m[m["observableId"] == obs]["observableParameters"].nunique() > 1:
            suffix = " (" + (re.search(r"nExpID\d", str(series)).group(0) if re.search(r"nExpID\d", str(series)) else str(series)) + ")"
        times = g.groupby("simulationConditionId")["time"].nunique()
        if times.max() > 1:                                                          # a time course (one condition)
            course = [c for c in used if times[c] > 1]
            out.append({"conds": course, "obs": obs, "series": series if suffix else None, "xmap": None,
                        "title": obs.replace("__", " ").replace("observable_", "") + suffix + (" (time course)" if len(course) < len(used) else "")})
            used = [c for c in used if times[c] == 1]                                 # the conditions measured once: below, against their dose
            if not used:
                continue
        table = problem.conditions.loc[used].apply(pd.to_numeric, errors="coerce")
        column = max(table.columns, key=lambda c: table[c].nunique())
        varying = [c for c in table.columns if table[c].nunique() > 1]
        if len(used) <= 4 and len(varying) != 1:      # a few conditions that differ in several quantities (Smith 3B): one tick each, labelled
            labels = ["\n".join(f"{c.replace('extracellular_ROS', 'H2O2')} {table.loc[u, c]:g}" for c in varying) or u for u in used]
            out.append({"conds": used, "obs": obs, "xmap": {c: i for i, c in enumerate(used)}, "xlabel": "condition",
                        "ticks": labels, "title": obs.replace("__", " ")})
        elif table[column].nunique() > 1:
            out.append({"conds": used, "obs": obs, "xmap": table[column].to_dict(), "xlabel": column,
                        "title": obs.replace("__", " ")})
        else:                                                                       # nothing varies: one tick per condition
            out.append({"conds": used, "obs": obs, "xmap": {c: i for i, c in enumerate(used)}, "xlabel": "condition",
                        "title": obs.replace("__", " ")})
    return out


def short(route: str) -> str:
    s = route.replace("PyAntiGen / ", "PyAntiGen, ").replace("PEtab -> AMICI directly", "PEtab straight to AMICI")
    return s.replace(" / ", ", ")


def scatter_figure(problem, sims_of, nll, labels, colors, order, failed, out, name):
    """Model against measurement for every row, one panel per signal (the part of the observable id before the first underscore), log-log, with the
    identity line: for a problem whose hundreds of (condition, observable) pairs cannot each have a panel (Raimundez: 79 scaled blots in 170 conditions)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    meas = problem.measurements
    signals = list(dict.fromkeys(meas["observableId"].str.split("_").str[0]))
    ncols = min(len(signals), 5)
    nrows = math.ceil(len(signals) / ncols)
    n_legend = math.ceil((len(order) + 1) / 2)                       # rows of the two-column legend
    legend_in = 0.22 * n_legend + 0.15                               # inches kept free under the panels for it
    height = 3.4 * nrows + 0.8 + legend_in
    fig, axes = plt.subplots(nrows, ncols, figsize=(max(3.6 * ncols, 9.0), height), facecolor=SURFACE, squeeze=False)
    axes = axes.ravel()
    for ax, sig in zip(axes, signals):
        ax.set_facecolor(SURFACE)
        sel = meas["observableId"].str.split("_").str[0] == sig
        lo, hi = np.inf, 0.0
        for key in ["published"] + order[::-1]:
            sims = sims_of[key]
            rows = sims[sims["observableId"].str.split("_").str[0] == sig]
            col = "#8a8985" if key == "published" else colors[key]
            ax.scatter(rows["measurement"].clip(lower=1e-6), rows["simulation"].clip(lower=1e-6), s=9, color=col, alpha=0.7, zorder=2 if key == "published" else 3,
                       marker="x" if key == "published" else "o", linewidths=0.7)
            lo, hi = min(lo, rows["measurement"].clip(lower=1e-6).min(), rows["simulation"].clip(lower=1e-6).min()), max(hi, rows["measurement"].max(), rows["simulation"].max())
        ax.plot([lo, hi], [lo, hi], color=INK, lw=0.8, zorder=1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        if hi / lo < 30:                                             # a narrow range: label 1, 2, 5 so that the axis is readable
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
                axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_minor_formatter(NullFormatter())
        ax.set_title(f"{sig} ({int(sel.sum())} points)", loc="left", fontsize=9.5, color=INK)
        ax.set_xlabel("measurement", color=MUTED, fontsize=8)
        ax.set_ylabel("model", color=MUTED, fontsize=8)
        ax.grid(True, color=GRID, linewidth=0.7)
        ax.tick_params(colors=MUTED, labelsize=8, length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    for ax in axes[len(signals):]:
        ax.axis("off")
    handles = [plt.Line2D([], [], marker="x", color="#8a8985", lw=0, label=f"{labels['published']}  (NLL {nll['published']:+.1f})")]
    handles += [plt.Line2D([], [], marker="o", color=colors[k], lw=0, label=f"{labels[k]}  (NLL {nll[k]:+.1f})") for k in order]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.2 / height), frameon=False, fontsize=8, ncol=2, labelcolor=INK)
    fig.suptitle(f"{name}: model against measurement, re-simulated with PEtab's reference simulator (black line: identity)", x=0.01, ha="left", fontsize=12 if ncols >= 3 else 10, color=INK)
    fig.tight_layout(rect=[0, (legend_in + 0.2) / height, 1, 0.96])
    fig.savefig(out / "fits.png", dpi=150, facecolor=SURFACE)
    print("wrote", out / "fits.png")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--problem", default="Zheng_PNAS2012")
    ap.add_argument("--petab", default=None)
    args = ap.parse_args(argv)
    out = HERE / args.problem
    petab = args.petab or str(ROOT.parent / "petab-benchmark-problems" / "problems" / args.problem / "v1")

    problem = load_petab(petab)
    fits = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((out / "fits").glob("*.json"))]
    if not fits:
        sys.exit(f"no fits in {out / 'fits'}")

    steady = bool(np.isinf(problem.measurements["time"].astype(float)).all())       # every measurement at time = inf (Blasi): a steady state, no time course to draw
    span = 1.0 if steady else problem.measurements["time"].max() - problem.measurements["time"].min()
    per_unit = max(1.0, 100.0 / span) if span <= 1000 else 1000.0 / span      # about 100 points per curve, at least one per time unit; on a long window about 1000
    # hundreds of (condition, observable) pairs cannot each have a panel: the simulation at every measurement, against the measurement
    many = steady or len(set(zip(problem.measurements["simulationConditionId"], problem.measurements["observableId"]))) > 100
    noise = noise_names(problem)
    dense = (lambda pr, params, pu: simulate_petab(pr, {k: v for k, v in params.items() if k not in noise})) if many else _dense      # noqa: E731
    # Chen: RoadRunner cannot integrate the fitted vectors, so the curves and the NLLs come from AMICI (chen_score_amici.py: curves/<label>.csv, scores_amici.json; see compare_fits.py)
    amici_scores = json.loads((out / "scores_amici.json").read_text(encoding="utf-8")) if (out / "scores_amici.json").exists() else {}

    def from_amici(label):
        c = pd.read_csv(out / "curves" / f"{label}.csv").rename(columns={"condition": "simulationConditionId", "observable": "observableId"})
        c["observableParameters"] = np.nan
        return c

    if amici_scores:
        curves = {"published": from_amici("published")}
        nll = {"published": amici_scores["published"]["nll"]}
    else:
        curves = {"published": dense(problem, nominal_values(problem), per_unit)}
        # every NLL on the footing of a profiled sigma (the engine's concentrated likelihood): a fit that carries its sigmas has n_g/2 more per estimated group (profile_const of the published point, the same groups), taken off below;
        # compare_fits does the same per fit, so the legend and the table agree
        published = score(problem, nominal_values(problem))
        nll = {"published": published["nll"]}
    for f in fits:
        try:
            if amici_scores:
                if amici_scores.get(f["label"], {}).get("nll") is None:
                    raise RuntimeError("AMICI cannot integrate this parameter vector")
                curves[f["label"]] = from_amici(f["label"])
                nll[f["label"]] = amici_scores[f["label"]]["nll"]
                continue
            curves[f["label"]] = dense(problem, f["params"], per_unit)
            sc = score(problem, f["params"], joint=carries_noise(problem, f["params"]))
            nll[f["label"]] = sc["nll"] - (published.get("profile_const", 0.0) if sc.get("noise_model") == "joint" else 0.0)
        except RuntimeError:                      # the reference solver cannot integrate this fitted vector (stiff corner of the box)
            curves[f["label"]], nll[f["label"]] = None, math.nan
            print(f"  {f['label']}: the reference solver cannot simulate this parameter vector; not drawn")

    labels = {"published": "PEtab's published parameters"}
    several_starts = len({f.get("seed", 1) for f in fits}) > 1
    labels.update({f["label"]: short(f["route"]) + deriv_note(f) + (f" [start {f.get('seed', 1)}]" if several_starts else "")
                   for f in fits})
    drawn = [k for k in curves if k != "published" and curves[k] is not None]
    failed = [k for k in curves if k != "published" and curves[k] is None]
    order = sorted(drawn, key=lambda k: nll[k])
    best = min(nll[k] for k in order)
    spare = iter(SPARE)
    colors = {k: ROUTE_COLOR.get(k) or ROUTE_COLOR.get(re.sub(r"_seed\d+$", "", k)) or next(spare) for k in order}      # a route keeps its colour at any start

    if many:
        scatter_figure(problem, {k: curves[k] for k in ["published"] + order}, nll, labels, colors, order, failed, out, args.problem)
        for k in order:
            print(f"  {nll[k]:+10.4f}  {labels[k]}")
        print(f"  {nll['published']:+10.4f}  {labels['published']}")
        return

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    panels = panel_keys(problem)
    spread = max(nll[k] for k in order) - best
    dec = 3 if spread < 5 else 1                           # show the digits that tell the routes apart
    long_legend = len(order) > 4                           # many routes: the legend goes under the panels, in two columns
    ncols = min(4, len(panels)) if long_legend else 4      # one panel is not drawn in a quarter of a four-column figure
    nrows = math.ceil((len(panels) + (0 if long_legend else 1)) / ncols)
    legend_in = 0.2 * math.ceil((len(order) + len(failed) + 2) / 2) + 0.35 if long_legend else 0.0     # inches under the panels for the legend
    height = 2.7 * nrows + 0.8 + legend_in
    fig, axes = plt.subplots(nrows, ncols, figsize=(max(3.6 * ncols, 8.5 if long_legend else 0), height), facecolor=SURFACE, squeeze=False)
    axes = axes.ravel()
    meas = problem.measurements
    conds_all = list(dict.fromkeys(meas["simulationConditionId"]))
    for ax, panel in zip(axes, panels):
        ax.set_facecolor(SURFACE)
        obs, xmap = panel["obs"], panel["xmap"]
        series = panel.get("series")                      # one ELISA series of an observable (None: all of them)
        sel = meas["simulationConditionId"].isin(panel["conds"]) & ((meas["observableId"] == obs) if obs else True)
        if series is not None:
            sel &= meas["observableParameters"] == series
        d = meas[sel]
        xof = (lambda t: t["time"]) if xmap is None else (lambda t: t["simulationConditionId"].map(xmap))
        for key in ["published"] + order[::-1]:           # worst route first, widest: the best is the thin line on top
            c = curves[key]
            cs = c[c["simulationConditionId"].isin(panel["conds"]) & ((c["observableId"] == obs) if obs else True)]
            if series is not None:
                cs = cs[cs["observableParameters"] == series]
            for _o, g in (cs.groupby(["observableId", "simulationConditionId"]) if xmap is None else [(None, cs)]):   # one line per condition
                g = g.assign(_x=xof(g)).sort_values("_x")
                mark = dict(marker="o", markersize=7, markerfacecolor="none") if len(g) == 1 or xmap is not None else {}   # points, not a line
                categorical = xmap is not None and panel["xlabel"] == "condition"       # separate conditions: points, no line
                if key == "published":
                    ax.plot(g["_x"], g["simulation"], color="#8a8985", lw=1.3, ls="none" if categorical else (0, (4, 3)), zorder=2, **mark)
                else:
                    rank = order.index(key)
                    ax.plot(g["_x"], g["simulation"], color=colors[key], zorder=3, ls="none" if categorical else "-",
                            lw=1.4 + 1.8 * rank / max(len(order) - 1, 1), **mark)
        ax.scatter(xof(d), d["measurement"], s=16, color=INK, zorder=5, edgecolor=SURFACE, linewidth=0.6)
        if xmap is not None and panel["xlabel"] == "condition":
            ax.set_xticks(range(len(panel["conds"])), panel.get("ticks") or [c.split("__")[-1] for c in panel["conds"]],
                          fontsize=6.5)
            ax.set_xlim(-0.5, len(panel["conds"]) - 0.5)
        elif xmap is not None and (lambda pos: len(pos) > 1 and max(pos) / min(pos) >= 99)([v for v in xmap.values() if v > 0]):
            if min(xmap.values()) > 0:
                ax.set_xscale("log")
            else:                                         # a dose of zero is there too (Schwen's IR sum)
                ax.set_xscale("symlog", linthresh=min(v for v in xmap.values() if v > 0))
        if (problem.observables["observableTransformation"].reindex([obs]).iloc[0] if obs and "observableTransformation" in problem.observables
                else "lin") in ("log", "log10"):
            ax.set_yscale("log")                          # the observable is fitted on a log scale, so it is drawn on one
        ax.set_title(panel["title"], loc="left", fontsize=9.5, color=INK)
        ax.grid(True, color=GRID, linewidth=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED, labelsize=8, length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    for ax in axes[len(panels):]:
        ax.axis("off")
    # legend goes in the first free cell
    leg = axes[len(panels)] if not long_legend and len(panels) < len(axes) else None
    handles = [plt.Line2D([], [], color="#8a8985", lw=1.3, ls=(0, (4, 3)),
                          label=f"{labels['published']}  (NLL {nll['published']:+.{dec}f})"),
               plt.Line2D([], [], marker="o", color=INK, lw=0, markersize=5, label="measurements")]
    handles += [plt.Line2D([], [], color=colors[k], lw=2.2, label=f"{labels[k]}  (NLL {nll[k]:+.{dec}f})") for k in order]
    for k in failed:                                  # drawn as a legend entry only: the reference solver cannot simulate it
        handles.append(plt.Line2D([], [], color="none", label=f"{labels[k]}: not drawn, the reference solver fails there"))
    if leg is not None:
        leg.legend(handles=handles, loc="center left", frameon=False, fontsize=7.6, labelcolor=INK, handlelength=2.2)
    else:
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.35 / height), frameon=False, fontsize=8, ncol=2,
                   labelcolor=INK)
    for ax, panel in zip(axes, panels):
        if panel.get("xlabel") != "condition":
            ax.set_xlabel(panel.get("xlabel", "time"), color=MUTED, fontsize=8, labelpad=2)
    fig.suptitle(f"{args.problem}: final fit of every route, re-simulated with " + ("AMICI (PEtab importer)" if amici_scores else "PEtab's reference simulator") + "",
                 x=0.01, ha="left", fontsize=12 if len(args.problem) < 24 else 10, color=INK)             # a long problem name must fit the width
    fig.text(0.01, 0.005, f"Lower NLL is better; routes within {spread:.2f} NLL of each other overlay. One start per curve, "
             "so routes may end in different optima." if spread < 5 else
             "Lower NLL is better. One start per curve: routes end in different optima" + (
                 ", and the published parameters were not fitted with this objective's free noise parameters."
                 if noise_names(problem) - {"sigma"} else ", and the published parameters are PEtab's nominal values, not a fit."), fontsize=8, color=MUTED, va="bottom", wrap=True)
    fig.tight_layout(rect=[0, (legend_in + 0.3) / height if long_legend else 0.035, 1, 0.97])
    fig.savefig(out / "fits.png", dpi=150, facecolor=SURFACE)
    print("wrote", out / "fits.png")
    for k in order:
        print(f"  {nll[k]:+10.4f}  {labels[k]}")
    print(f"  {nll['published']:+10.4f}  {labels['published']}")


if __name__ == "__main__":
    main()
