"""Rahman_MBS2016: the PyAntiGen project reproduces the PEtab problem (an infection that worsens through three stages and is treated; one condition, 23
yearly prevalences, sigma 1 declared on every measurement, nine estimated parameters)."""
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))

from petab2pyantigen import emit
from petab2pyantigen.petab_reader import load_petab
from petab2pyantigen.reference import log_likelihood, nominal_values, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Rahman_MBS2016"
MODEL = "Rahman_MBS2016"


def test_generated_model():
    """16 reactions (recruitment, infection, 2 worsening, 2 improvement, 3 treatment, 7 deaths), 7 species in one compartment, 5 rules."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 16
    assert len(re.findall(r"^substanceOnly species \w+ in C1$", text, flags=re.M)) == 7
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 5
    assert "treated_transmission_rate := treated_transmission_relative * infected_moderate_transmission_rate" in rules
    assert any(r.startswith("observable_prevalence := (1 - susceptible_C1 / (") and r.endswith(") * percent") for r in rules)
    assert "death_treated_weak : treated_weak_C1 ->; treated_weak_death_rate * (treated_weak_C1/V_C1)" in text


def test_petab_reference_matches_the_benchmarks_own_simulations(rahman_petab):
    """All 23 rows agree (the table has an index column and starts at the SBML's own initial prevalence, 0.2019)."""
    problem = load_petab(rahman_petab)
    sims = simulate_petab(problem)
    ref = problem.simulations.sort_values("time")
    assert len(sims) == 23 == len(ref)
    np.testing.assert_allclose(sims.sort_values("time")["simulation"].to_numpy(), ref["simulation"].to_numpy(), rtol=1e-6)


def test_every_rate_equals_the_sbml_at_random_states(rahman_petab):
    """The seven time derivatives of the generated model equal the SBML's at random numbers of people and random parameters (the force of infection is a rule
    of all of them)."""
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
    problem = load_petab(rahman_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 7
    ref_ids = set(ref.model.getFloatingSpeciesIds())
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.5, 0.5))
                ref[p] = v
                mine[p] = v
        for s in species:
            sid = s.removesuffix("_C1")
            assert sid in ref_ids
            v = float(10 ** rng.uniform(2, 7))
            ref[sid] = v
            mine[s] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            assert got[s] == pytest.approx(want[s.removesuffix("_C1")], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(rahman_petab):
    """The prevalence equals PEtab's at the nominal parameters and at random ones, and so does the log-likelihood."""
    r = compare(rahman_petab, PROJECT, "Rahman")
    assert r["n"] == 23
    assert r["max_abs"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(rahman_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(rahman_petab, PROJECT, "Rahman", pars)
    assert r["max_abs"] < 1e-5 * max(1.0, float(r["table"]["simulation"].abs().max()))
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_data_are_petabs_measurements(rahman_petab):
    problem = load_petab(rahman_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements.sort_values("time")
    assert list(data["time"]) == list(meas["time"])
    np.testing.assert_allclose(data["observable_prevalence"], meas["measurement"], rtol=1e-12)
    assert (meas["noiseParameters"].astype(float) == 1.0).all()


def test_the_fitted_parameters_are_petabs_estimated_ones(rahman_petab, project_modules):
    """Nine parameters, all log10, with PEtab's bounds and nominal values as starts."""
    problem = load_petab(rahman_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Rahman
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 9
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert (table["parameterScale"] == "log10").all()
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Rahman.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_a_declared_sigma(rahman_petab):
    """One block of 23 points with sigma 1 declared, 9 parameters and no estimated sigma, as PEtab; the engine's NLL is the reference's, which is PEtab's
    log-likelihood less the Gaussian constant."""
    from compare_fits import score
    problem = load_petab(rahman_petab)
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Rahman", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "1 block(s), 23 points, k=9 parameters + 0 estimated sigma(s) = 9" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-6)
    assert sc["neg_log_l"] == pytest.approx(-log_likelihood(problem, simulate_petab(problem)), abs=1e-9)
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 23 * np.log(2 * np.pi), abs=1e-9)
