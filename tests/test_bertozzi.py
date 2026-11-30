"""Bertozzi_PNAS2020: the PyAntiGen project reproduces the PEtab problem (a susceptible-infected-recovered model of California and New York: 3 species, 2 reactions, two conditions that name the
state's estimated parameters, 22 daily counts of the confirmed infected with an estimated standard deviation per state, 6 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Bertozzi_PNAS2020"
MODEL = "Bertozzi_PNAS2020"
FITTED = ("R0_NY", "gamma_NY", "I0_NY", "R0_CA", "gamma_CA", "I0_CA")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """2 reactions (the SBML's), 3 species in one compartment, 3 rules: the infection rate and the two observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 2
    assert len(re.findall(r"^substanceOnly species \w+ in Compartment$", text, flags=re.M)) == 3
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["beta_N := R0_ * gamma_ / N_", "y_I_CA := I__Compartment", "y_I_NY := I__Compartment"]


def test_what_the_conversion_relies_on_in_the_sbml(bertozzi_petab):
    """Initial assignments I = I0_, S = N_ - I0_ and beta_N = R0_ * gamma_ / N_; mass-action infection (S + I -> 2 I) and recovery; two conditions that set the population to a number and I0_, R0_ and
    gamma_ to the names of the state's estimated parameters; both observables are the infected, with the standard deviation of the state (an estimated parameter) as the noise formula and no
    noiseParameters column; 11 daily counts per state."""
    problem = load_petab(bertozzi_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("compartment").getSize() == 1.0 and model.getNumSpecies() == 3 and model.getNumReactions() == 2
    assert {a.getSymbol(): libsbml.formulaToL3String(a.getMath()).replace(" ", "") for a in model.getListOfInitialAssignments()} == {
        "I_": "times(I0_)", "S_": "N_-I0_", "beta_N": "R0_*gamma_/N_"}                  # libsbml writes the one-factor product `I0_` as times(I0_)
    infection = model.getReaction("infection")
    assert [(r.getSpecies(), r.getStoichiometry()) for r in infection.getListOfReactants()] == [("S_", 1.0), ("I_", 1.0)]
    assert [(p.getSpecies(), p.getStoichiometry()) for p in infection.getListOfProducts()] == [("I_", 2.0)]
    assert libsbml.formulaToL3String(infection.getKineticLaw().getMath()) == "beta_N * I_ * S_"
    assert libsbml.formulaToL3String(model.getReaction("recovery").getKineticLaw().getMath()) == "gamma_ * I_"
    cond = problem.conditions
    assert cond.loc["u_CA", "N_"] == "39560000" and cond.loc["u_NY", "N_"] == "19540000" or float(cond.loc["u_CA", "N_"]) == 39560000
    assert list(cond.loc["u_CA", ["I0_", "R0_", "gamma_"]]) == ["I0_CA", "R0_CA", "gamma_CA"] and list(cond.loc["u_NY", ["I0_", "R0_", "gamma_"]]) == ["I0_NY", "R0_NY", "gamma_NY"]
    obs = problem.observables
    assert dict(zip(obs.index, obs["observableFormula"])) == {"y_I_NY": "I_", "y_I_CA": "I_"} and dict(zip(obs.index, obs["noiseFormula"])) == {"y_I_NY": "sd_I_NY", "y_I_CA": "sd_I_CA"}
    assert "noiseParameters" not in problem.measurements.columns and len(problem.measurements) == 22
    assert problem.measurements.groupby("simulationConditionId")["time"].apply(lambda t: sorted(t)).apply(lambda t: t == list(range(11))).all()
    table = problem.parameters
    assert all(table.loc[n, "estimate"] == 1 for n in ("sd_I_CA", "sd_I_NY", *FITTED))


def test_petab_reference_matches_the_benchmarks_own_simulations(bertozzi_petab):
    """All 22 rows agree to 1e-6 relative (1.2e-7 at most)."""
    problem = load_petab(bertozzi_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 22
    assert np.abs((sims["simulation"].values - ref["simulation"].values) / ref["simulation"].values).max() < 1e-6


def test_every_rate_equals_the_sbml_at_random_states(bertozzi_petab):
    """The three time derivatives equal the SBML's at random amounts, a random population and random R0 and gamma (beta_N is a rule here and a constant with an initial assignment in the SBML)."""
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
    problem = load_petab(bertozzi_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    for _ in range(5):
        values = {}
        for p, lo, hi in (("N_", 4, 8), ("R0_", -0.5, 0.7), ("gamma_", -2, -0.5), ("I0_", 2, 4)):
            values[p] = float(10 ** rng.uniform(lo, hi))
            ref[p] = values[p]
            mine[p] = values[p]
        ref["beta_N"] = values["R0_"] * values["gamma_"] / values["N_"]          # the SBML's beta_N is a constant with an initial assignment: RoadRunner does not follow R0_ and gamma_
        for s, lo, hi in (("S_", 4, 8), ("I_", 2, 5), ("R_", 0, 5)):
            v = float(10 ** rng.uniform(lo, hi))
            ref[s] = v
            mine[f"{s}_Compartment"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in ("S_", "I_", "R_"):
            assert got[f"{s}_Compartment"] == pytest.approx(want[s], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(bertozzi_petab):
    """The 22 simulated counts equal PEtab's at the nominal parameters and at two sets with the six estimated parameters moved by up to 12% and 26% (each state's I0, R0 and gamma reach the model
    through Update_opt_parameters); the log-likelihood to 1e-8."""
    r = compare(bertozzi_petab, PROJECT, "Bertozzi")
    assert r["n"] == 22
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(bertozzi_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in FITTED}
        r = compare(bertozzi_petab, PROJECT, "Bertozzi", pars)
        assert r["max_rel"] < 1e-7
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)


def test_the_data_and_conditions_are_petabs(bertozzi_petab):
    """A row per state and day, the column of the state's observable (22 numbers); the conditions table has PEtab's population and the names of the state's parameters."""
    problem = load_petab(bertozzi_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 22
    for row in problem.measurements.itertuples():
        line = data[(data["condition"] == row.simulationConditionId) & (data["time"] == row.time)].iloc[0]
        assert line[row.observableId] == row.measurement
    assert int(data[["y_I_CA", "y_I_NY"]].notna().sum().sum()) == 22
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv", dtype=str).set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore").astype(str)
    assert (mine.loc[petab.index, petab.columns].values == petab.values).all()


def test_the_fitted_parameters_are_petabs_estimated_ones(bertozzi_petab, project_modules):
    """The six parameters PEtab estimates besides the two standard deviations (profiled by the engine), on a log10 scale, with PEtab's bounds, started at the nominal point (R0_NY on its lower bound)."""
    problem = load_petab(bertozzi_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Bertozzi
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) - {"sd_I_CA", "sd_I_NY"} == set(FITTED)
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Bertozzi.parameter_scale == "log10" and set(table.loc[list(FITTED), "parameterScale"]) == {"log10"}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Bertozzi.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)


def test_objective_at_nominal_is_petabs_with_two_profiled_sigmas(bertozzi_petab):
    """Two estimated standard deviations (one per state), 22 points, 6 parameters: the engine's concentrated NLL is the reference's score with each sigma at its ML value."""
    from compare_fits import score
    problem = load_petab(bertozzi_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 2
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Bertozzi", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "2 block(s), 22 points, k=6 parameters + 2 estimated sigma(s) = 8" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
