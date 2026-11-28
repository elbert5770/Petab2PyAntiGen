"""Oliveira_NatCommun2021: the PyAntiGen project reproduces the PEtab problem (COVID-19 with hospital and ICU stages; one condition, 60 daily cumulative cases and
60 deaths, sigma 1 declared, twelve estimated parameters of which ten matter, a piecewise transmission rate with a fitted switch time)."""
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))

from petab2pyantigen.petab_reader import load_petab
from petab2pyantigen.reference import log_likelihood, nominal_values, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Oliveira_NatCommun2021"
MODEL = "Oliveira_NatCommun2021"


def test_generated_model():
    """13 reactions (infection, eleven transitions from one table, the count of symptomatic cases), 9 species, 12 rules (nine rates, the transmission, two observables)."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 13
    assert len(re.findall(r"^substanceOnly species \w+ in Interior$", text, flags=re.M)) == 9
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 12
    assert "beta := piecewise(beta_0, time < t_1, beta_1)" in rules
    assert "cumulative_cases := Cumulative_cases_Interior" in rules


def test_what_the_conversion_relies_on_in_the_condition(oliveira_petab):
    """The only condition sets beta_2_multiplier = 0, so beta is beta_1 after t_1 whatever beta_2 and t_2 are: they are left out of the model."""
    problem = load_petab(oliveira_petab)
    assert list(problem.conditions.index) == ["interior"]
    assert float(problem.conditions.loc["interior", "beta_2_multiplier"]) == 0.0
    base = simulate_petab(problem).sort_values(["observableId", "time"])["simulation"].to_numpy()
    moved = simulate_petab(problem, {"beta_2": 1.7, "t_2": 55.0}).sort_values(["observableId", "time"])["simulation"].to_numpy()
    np.testing.assert_allclose(moved, base, rtol=1e-9)


def test_every_rate_equals_the_sbml_at_random_states(oliveira_petab):
    """The nine time derivatives equal the SBML's at random numbers of people and random parameters, before and after the switch of the transmission."""
    import roadrunner
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files

    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(oliveira_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 9
    ref_ids = set(ref.model.getFloatingSpeciesIds())
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for t_switch in (29.0, -1.0, 29.0):                                        # time 0 is before the switch, then after it
        for p, v in nominal_values(problem).items():
            if p in shared and p not in ("t_1", "population"):
                v = float(v * 10 ** rng.uniform(-0.3, 0.3))
                ref[p] = v
                mine[p] = v
        ref["t_1"] = mine["t_1"] = t_switch
        ref["beta_2_multiplier"] = 0.0
        for s in species:
            v = float(10 ** rng.uniform(2, 6))
            sid = s.removesuffix("_Interior")
            if sid in ref_ids:
                ref[sid] = v
            mine[s] = v
        want = {sid: ref[f"{sid}'"] for sid in ref_ids}                  # by name: for this SBML getRatesOfChange() is not in the order of the species ids
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            sid = s.removesuffix("_Interior")
            if sid in ref_ids:
                assert got[s] == pytest.approx(want[sid], rel=1e-9, abs=1e-6), s
        # the cumulative cases: the SBML's rate rule on a boundary species is this species' source reaction
        assert got["Cumulative_cases_Interior"] == pytest.approx(ref["kappa"] * ref["p_symp_rate"] * ref["Exposed"], rel=1e-9)


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(oliveira_petab):
    """Both counts equal PEtab's at the nominal parameters and at random ones (the switch time t_1 and the initial fractions move too)."""
    r = compare(oliveira_petab, PROJECT, "Oliveira")
    assert r["n"] == 120
    assert r["max_abs"] < 1e-7 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(oliveira_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(oliveira_petab, PROJECT, "Oliveira", pars)
    assert r["max_abs"] < 1e-7 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements(oliveira_petab):
    problem = load_petab(oliveira_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    for obs in ("cumulative_cases", "cumulative_deaths"):
        meas = problem.measurements[problem.measurements["observableId"] == obs].sort_values("time")
        assert list(data["time"]) == list(meas["time"])
        np.testing.assert_allclose(data[obs], meas["measurement"], rtol=1e-12)
    assert problem.parameters.loc[["sd_cumulative_cases", "sd_cumulative_deaths"], "nominalValue"].eq(1.0).all()
    assert problem.parameters.loc[["sd_cumulative_cases", "sd_cumulative_deaths"], "estimate"].eq(0).all()


def test_the_fitted_parameters_are_petabs_estimated_ones_less_the_two_that_do_nothing(oliveira_petab, project_modules):
    problem = load_petab(oliveira_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Oliveira
    estimated = set(table.index[table["estimate"] == 1])
    assert estimated - set(BOUNDS) == {"t_2", "beta_2"} and set(BOUNDS) <= estimated and len(BOUNDS) == 10
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Oliveira.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_a_declared_sigma(oliveira_petab):
    """Two blocks (deaths, cases) of 60 points with sigma 1 declared, 10 parameters; the engine's NLL is the reference's."""
    from compare_fits import score
    problem = load_petab(oliveira_petab)
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Oliveira", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "2 block(s), 120 points, k=10 parameters + 0 estimated sigma(s) = 10" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+e?\+?\d*)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], rel=1e-5)                          # printed with six digits
    assert sc["neg_log_l"] == pytest.approx(-log_likelihood(problem, simulate_petab(problem)), abs=1e-6 * abs(sc["neg_log_l"]))
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 120 * np.log(2 * np.pi), rel=1e-9)
