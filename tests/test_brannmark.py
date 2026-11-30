"""Brannmark_JBC2010: the PyAntiGen project reproduces the PEtab problem (insulin signalling through the receptor, IRS1 and a feedback: 9 species and 11 reactions; eight insulin conditions, each
pre-equilibrated without insulin; 43 measurements of three observables, four estimated noise parameters, 18 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Brannmark_JBC2010"
MODEL = "Brannmark_JBC2010"
SPECIES = ("IR", "IRins", "IRp", "IRiP", "IRi", "IRS", "IRSiP", "X", "Xp")
SERIES = {("IR1_P", "k_IRP_1Step"): "IR1_P_1Step", ("IRS1_P", "k_IRSiP_1Step"): "IRS1_P_1Step", ("IRS1_P", "k_IRSiP_2Step"): "IRS1_P_2Step", ("IRS1_P_DosR", "k_IRSiP_DosR"): "IRS1_P_DosR"}


def _column(row):
    """Which result column a measurement row is: PEtab's observable with the scale parameter of its data series."""
    return SERIES[(row["observableId"], row["observableParameters"])]


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """11 reactions (the SBML's), 9 species in one compartment, 5 rules: the insulin input and the four data series."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 11
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 9
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules[0] == "insulin := insulin_level_1 + insulin_level_2" and len(rules) == 5
    assert [r.split(" := ")[0] for r in rules[1:]] == ["IR1_P_1Step", "IRS1_P_1Step", "IRS1_P_2Step", "IRS1_P_DosR"]


def test_what_the_conversion_relies_on_in_the_sbml(brannmark_petab):
    """The insulin input is two steps (dose and time each) whose condition values are the dose and a time of 0 or 4 minutes; every measurement is pre-equilibrated in the condition without insulin
    (all four columns 0); the observables are scaled sums of species, untransformed; the four noise parameters and the four scales are estimated."""
    problem = load_petab(brannmark_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("cyt").getSize() == 1.0 and model.getNumReactions() == 11 and model.getNumSpecies() == 9
    rule = libsbml.formulaToL3String(model.getRule("insulin").getMath()) if model.getRule("insulin") else libsbml.formulaToL3String(model.getListOfRules()[0].getMath())
    assert rule.count("piecewise") == 2 and "insulin_dose_1" in rule and "insulin_time_2" in rule and "time - insulin_time_1" in rule
    cond = problem.conditions
    assert list(cond.index) == ["Dose_0", "Dose_001", "Dose_01", "Dose_1", "Dose_3", "Dose_10", "Dose_100", "TwoSteps"]
    assert (cond["insulin_time_1"].astype(float) == 0).all() and cond["insulin_time_2"].astype(float).tolist() == [0] * 7 + [4.0]
    assert cond.loc["TwoSteps", ["insulin_dose_1", "insulin_dose_2"]].astype(float).tolist() == [1.2, 8.8]
    assert cond.loc["Dose_100", "insulin_dose_2"] == 0 or float(cond.loc["Dose_100", "insulin_dose_2"]) == 0
    assert (cond.loc["Dose_0", ["insulin_dose_1", "insulin_dose_2"]].astype(float) == 0).all()
    assert set(problem.measurements["preequilibrationConditionId"]) == {"Dose_0"}
    obs = problem.observables
    assert dict(zip(obs.index, obs["observableFormula"].str.replace(" +", " ", regex=True))) == {
        "IR1_P": "observableParameter1_IR1_P * (IRp + IRiP)", "IRS1_P": "observableParameter1_IRS1_P * IRSiP", "IRS1_P_DosR": "observableParameter1_IRS1_P_DosR * IRSiP"}
    assert not (set(obs["observableTransformation"].dropna()) - {"lin"})
    table = problem.parameters
    assert set(problem.measurements["noiseParameters"]) == {"sigmaY1TimR", "sigmaY2TimR", "sigmaY2Step", "sigmaYDosR"} and len(problem.measurements) == 43
    assert all(table.loc[n, "estimate"] == 1 for n in ("sigmaY1TimR", "sigmaY2TimR", "sigmaY2Step", "sigmaYDosR", "k_IRP_1Step", "k_IRSiP_1Step", "k_IRSiP_2Step", "k_IRSiP_DosR"))


def test_petab_reference_matches_the_benchmarks_own_simulations(brannmark_petab):
    """All 43 rows agree to 3e-5 relative (the benchmark's table is at its own tolerance; 1.4e-5 at most)."""
    problem = load_petab(brannmark_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 43
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-12)
    assert np.abs(rel).max() < 3e-5


def test_every_rate_equals_the_sbml_at_random_states(brannmark_petab):
    """The nine time derivatives equal the SBML's at random amounts, random rate constants and a random insulin level (all eleven rate laws)."""
    import tellurium as te
    import roadrunner
    from pyantigen.generate.antimony_utils import load_antimony_files

    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(brannmark_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    rates = ["k1a", "k1aBasic", "k1b", "k1c", "k1d", "k1e", "k1f", "k1g", "k1r", "k21", "k22", "k3", "km2", "km3"]
    assert set(rates) <= set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(4):
        for p in rates:
            v = float(10 ** rng.uniform(-3, 2))
            ref[p] = v
            mine[p] = v
        dose = float(10 ** rng.uniform(-2, 2))
        ref["insulin_dose_1"], ref["insulin_time_1"], ref["insulin_dose_2"] = dose, -1.0, 0.0      # the SBML's rule: insulin = dose_1 from t >= time_1
        mine["insulin_level_1"], mine["insulin_level_2"] = dose, 0.0
        for s in SPECIES:
            v = float(10 ** rng.uniform(-2, 1))
            ref[s] = v
            mine[f"{s}_Cyt"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Cyt"] == pytest.approx(want[s], rel=1e-10, abs=1e-12), s


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(brannmark_petab):
    """The 43 simulated values equal PEtab's at the nominal parameters (to 1e-7 relative: the pre-equilibration is a long integration here, a steady state there) and at a set where every parameter is
    moved up to 60% in either direction (the steady state is then another one), and with the basal uptake at its lower bound; the log-likelihood to 1e-7."""
    r = compare(brannmark_petab, PROJECT, "Brannmark", column_of=_column)
    assert r["n"] == 43
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(brannmark_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(v * 10 ** rng.uniform(-0.2, 0.2), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k, v in nominal.items()}
    r = compare(brannmark_petab, PROJECT, "Brannmark", pars, column_of=_column)
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    # the pre-equilibration is long enough when the slowest process of the resting cell, the basal uptake, is at its lower bound (a time constant of 1e6 minutes)
    r = compare(brannmark_petab, PROJECT, "Brannmark", dict(nominal, k1aBasic=1e-6), column_of=_column)
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements(brannmark_petab):
    """One row per condition and time, a column per data series (an observable with its own scale parameter), blank where it was not measured (43 numbers)."""
    problem = load_petab(brannmark_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 30
    for row in problem.measurements.itertuples():
        line = data[(data["condition"] == row.simulationConditionId) & (data["time"] == row.time)].iloc[0]
        assert line[_column({"observableId": row.observableId, "observableParameters": row.observableParameters})] == row.measurement
    assert int(data[list(SERIES.values())].notna().sum().sum()) == 43
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore").astype(float)
    assert np.array_equal(mine.loc[petab.index, petab.columns].values.astype(float), petab.values)


def test_the_fitted_parameters_are_petabs_estimated_ones(brannmark_petab, project_modules):
    """The 18 parameters PEtab estimates besides the noise (the four noise parameters are profiled by the engine), on a log10 scale, with PEtab's bounds, started at the nominal point."""
    problem = load_petab(brannmark_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Brannmark
    noise = {"sigmaY1TimR", "sigmaY2TimR", "sigmaY2Step", "sigmaYDosR"}
    estimated = set(table.index[table["estimate"] == 1]) - noise
    assert set(BOUNDS) == estimated and len(BOUNDS) == 18
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Brannmark.parameter_scale == "log10"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Brannmark.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)


def test_objective_at_nominal_is_petabs_with_four_profiled_sigmas(brannmark_petab):
    """Four estimated sigmas (one per data series; the seven dose conditions share one), 43 points, 18 parameters: the engine's concentrated NLL is the reference's score with each noise parameter
    at its ML value."""
    from compare_fits import score
    problem = load_petab(brannmark_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 4
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Brannmark", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "4 block(s), 43 points, k=18 parameters + 4 estimated sigma(s) = 22" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
