"""Fiedler_BMCSystBiol2016: the PyAntiGen project reproduces the PEtab problem (the Raf - MEK - ERK cascade with a feedback and two inhibitors: 6 species and 6 reactions, a clock-driven
rate constant k1max, 3 conditions, 72 measurements of two readouts on four gels, 22 estimated parameters, a sigma that is a product of two estimated parameters)."""
import os
import re
import subprocess
import sys
from pathlib import Path

import libsbml
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))

from petab2pyantigen.petab_reader import load_petab
from petab2pyantigen.reference import nominal_values, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Fiedler_BMCSystBiol2016"
MODEL = "Fiedler_BMCSystBiol2016"
SPECIES = ("RAF", "pRAF", "MEK", "pMEK", "ERK", "pERK")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def _column(row):
    """The module's observable of a PEtab measurement: the gel's scale parameter names the column (``s_pErk_20140430_gel1`` -> ``pErk_20140430_gel1``)."""
    return row["observableParameters"][len("s_"):]


def _mine():
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        return te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)


def test_generated_model():
    """6 reactions, 6 species in one compartment, 18 rules: the clock and k1max, and the eight scaled observables with the sigma of each."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 6
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 6
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 18 and sum(r.startswith("noise_") for r in rules) == 8
    assert "clock := piecewise(0, time < t_start, time - t_start)" in rules
    assert "noise_pErk_20140430_gel1 := s_pErk_20140430_gel1 * sigma_pErk" in rules


def test_what_the_conversion_relies_on_in_the_model_and_the_conditions(fiedler_petab):
    """The SBML has no pre-equilibration condition: it starts at the closed-form steady state of the cascade without inhibitors (initial assignments that read no inhibitor), the inhibitors
    are constants of each condition from t = 0, and PEtab's three conditions are the control, sorafenib 5 and UO126 30. The model's t_start is the solver's T_PREEQUIL."""
    problem = load_petab(fiedler_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    for s in SPECIES:
        ia = model.getInitialAssignment(s)
        assert ia is not None
        text = libsbml.formulaToL3String(ia.getMath())
        assert "Sorafenib" not in text and "UO126" not in text
    assert "preequilibrationConditionId" not in problem.measurements or problem.measurements["preequilibrationConditionId"].isna().all()
    c = problem.conditions
    assert [(float(c.loc[k, "Sorafenib"]), float(c.loc[k, "UO126"])) for k in ("model1_data1", "model1_data2", "model1_data3")] == [(0.0, 0.0), (5.0, 0.0), (0.0, 30.0)]
    assert model.getParameter("Sorafenib").getValue() == 0.0 and model.getParameter("UO126").getValue() == 0.0
    out = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    assert out.loc["model1_data2", "Sorafenib"] == 5.0 and out.loc["model1_data3", "UO126"] == 30.0
    params = pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_parameters.csv").set_index("Parameter")["Value"]
    project_text = (PROJECT / "Modules" / "Solver_settings.py").read_text()
    assert float(re.search(r"^T_PREEQUIL = (\S+)", project_text, flags=re.M).group(1)) == params["t_start"]


def test_the_pre_equilibration_is_the_sbml_initial_state(fiedler_petab):
    """The SBML's six closed-form initial amounts are the fixed point of the cascade at k1max = k10: integrating the generated model from the totals (the clock not yet started) reaches them to 1e-9,
    at nominal and at random parameters (the feedback and every constant move)."""
    import roadrunner
    problem = load_petab(fiedler_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    mine = _mine()
    rng = np.random.default_rng(0)
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    for trial in range(4):
        for p in sorted(shared):
            if p in ("Sorafenib", "UO126") or p.endswith("_total"):
                continue
            v = float(nominal_values(problem)[p] * (1.0 if trial == 0 else 10 ** rng.uniform(-0.3, 0.3)))
            ref[p] = v
            mine[p] = v
        ref.reset()
        mine["t_start"] = 1e12                                           # the clock stays at 0
        mine.reset()
        mine.integrator.relative_tolerance = 1e-12
        mine.integrator.absolute_tolerance = 1e-14
        mine.simulate(0, 3000, 2)
        for s in SPECIES:
            assert mine[f"{s}_Cyt"] == pytest.approx(ref[s], rel=1e-9, abs=1e-12), (trial, s)


def test_every_rate_equals_the_sbml_at_random_states_and_times(fiedler_petab):
    """The six time derivatives equal the SBML's at random amounts, random parameters, random inhibitor concentrations and at several times (the k1max transient, whose clock starts at t_start,
    which is 0 here)."""
    import roadrunner
    problem = load_petab(fiedler_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    mine = _mine()
    rng = np.random.default_rng(1)
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    assert {"K_1", "k10", "tau1", "Sorafenib", "UO126"} <= shared
    mine["t_start"] = 0.0
    for t in (0.0, 0.1, 0.5, 2.0, 7.0):
        for p in sorted(shared):
            if p in ("Sorafenib", "UO126"):
                v = float(rng.choice([0.0, rng.uniform(1, 40)]))
            elif p == "t_start":
                continue
            else:
                v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5)) if mine[p] != 0 else 0.0
            ref[p] = v
            mine[p] = v
        for s in SPECIES:
            v = float(10 ** rng.uniform(-3, 0))
            ref[s] = v
            mine[f"{s}_Cyt"] = v
        ref.model.setTime(t)
        mine.model.setTime(t)
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Cyt"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), (t, s)


def test_petab_reference_matches_the_benchmarks_own_simulations(fiedler_petab):
    """All 72 rows agree to 1e-6 (the benchmark's table is in the same order)."""
    problem = load_petab(fiedler_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 72
    assert (sims["observableId"].values == ref["observableId"].values).all() and np.allclose(sims["time"].astype(float), ref["time"].astype(float))
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-12)
    assert np.abs(rel).max() < 1e-6


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(fiedler_petab):
    """Every readout equals PEtab's at the nominal parameters and at random ones (every constant, the clock, the scales and the sigmas move)."""
    r = compare(fiedler_petab, PROJECT, "Fiedler", column_of=_column)
    assert r["n"] == 72
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(fiedler_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(2)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(fiedler_petab, PROJECT, "Fiedler", pars, column_of=_column)
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-6)


def test_the_data_and_the_noise_rules_are_petabs(fiedler_petab):
    """Each of the 72 measurements is in the data file, in the column of its readout and gel (replicates in further rows); the noise of a row is its two named parameters multiplied."""
    problem = load_petab(fiedler_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert data.drop(columns=["condition", "time"]).notna().sum().sum() == len(problem.measurements) == 72
    m = problem.measurements.assign(col=problem.measurements.apply(_column, axis=1))
    for (cond, t, col), g in m.groupby(["simulationConditionId", "time", "col"]):
        got = data[(data["condition"] == cond) & (data["time"] == t)][col].dropna().to_numpy()
        assert sorted(got) == pytest.approx(sorted(g["measurement"]))
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text()
    for _, row in problem.measurements.drop_duplicates("noiseParameters").iterrows():
        scale, sigma = row["noiseParameters"].split(";")
        assert f"noise_{_column(row)} := {scale} * {sigma}" in rules
        assert scale == row["observableParameters"]
    assert problem.observables.loc["pErk", "noiseFormula"] == "noiseParameter1_pErk*noiseParameter2_pErk"


def test_the_fitted_parameters_are_petabs_estimated_ones(fiedler_petab, project_modules):
    """The 22 parameters PEtab estimates, all log10 with its own bounds, started at the nominal values."""
    problem = load_petab(fiedler_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Fiedler
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 22
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Fiedler.parameter_scale == "log10"
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Fiedler.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_the_models_own_sigma(fiedler_petab):
    """The sigma of each point is a rule (two estimated parameters multiplied), so the objective is PEtab's full likelihood (``compare_fits`` must not profile the scale and the sigma out as
    noise parameters); the engine's NLL equals the reference's."""
    from compare_fits import noise_names, score, signal_noise
    problem = load_petab(fiedler_petab / "problem.yaml")
    assert signal_noise(problem) and noise_names(problem) == set()
    table = problem.parameters
    nominal = nominal_values(problem)
    sc = score(problem, {k: nominal[k] for k in table.index[table["estimate"] == 1]})
    assert sc["noise_model"] == "signal"
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Fiedler", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "12 block(s), 72 points, k=22 parameters + 0 estimated sigma(s) = 22" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 72 * np.log(2 * np.pi), abs=1e-6)
