"""Okuonghae_ChaosSolitonsFractals2020: the PyAntiGen project reproduces the PEtab problem (COVID-19 in Lagos; one condition, 46 days of cumulative and active detected
cases, two estimated noise parameters, fourteen estimated model parameters)."""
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
PROJECT = ROOT / "problems" / "Okuonghae_ChaosSolitonsFractals2020"
MODEL = "Okuonghae_ChaosSolitonsFractals2020"


def test_generated_model():
    """10 reactions (infection and nine transitions from one table), 8 species in one compartment, 4 rules (the population, the force of infection, two observables)."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 10
    assert len(re.findall(r"^substanceOnly species \w+ in Lagos$", text, flags=re.M)) == 8
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 4
    assert "observable_ActiveCases := detected_Lagos" in rules
    assert "symptomatic_to_detected_and_detected_cumulative : symptomatic_Lagos -> detected_Lagos + detected_cumulative_Lagos;" in text


def test_what_the_conversion_relies_on_in_the_condition(okuonghae_petab):
    """The only condition sets eps = delta = 0 (the SBML's eps = 0.8 is overridden), so the factor (1 - eps)(1 - delta) of the force of infection is 1: they are
    left out of the model. PEtab's simulation must use the condition's values, not the SBML's."""
    problem = load_petab(okuonghae_petab)
    assert list(problem.conditions.index) == ["cond1"]
    assert float(problem.conditions.loc["cond1", "eps"]) == 0.0 and float(problem.conditions.loc["cond1", "delta"]) == 0.0


def test_every_rate_equals_the_sbml_at_random_states(okuonghae_petab):
    """The eight time derivatives equal the SBML's at random numbers of people and random parameters (with the condition's eps = delta = 0)."""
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
    problem = load_petab(okuonghae_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 8
    ref_ids = set(ref.model.getFloatingSpeciesIds())
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.3, 0.3))
                ref[p] = v
                mine[p] = v
        ref["eps"] = 0.0
        ref["delta"] = 0.0
        for s in species:
            v = float(10 ** rng.uniform(2, 6))
            sid = s.removesuffix("_Lagos")
            ref[sid] = v
            mine[s] = v
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            sid = s.removesuffix("_Lagos")
            assert got[s] == pytest.approx(ref[f"{sid}'"], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(okuonghae_petab):
    """Both counts equal PEtab's at the nominal parameters and at random ones (the initial numbers of people move too)."""
    r = compare(okuonghae_petab, PROJECT, "Okuonghae")
    assert r["n"] == 92
    assert r["max_abs"] < 1e-7 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(okuonghae_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1 and not k.startswith("sd_")}
    r = compare(okuonghae_petab, PROJECT, "Okuonghae", pars)
    assert r["max_abs"] < 1e-7 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements(okuonghae_petab):
    problem = load_petab(okuonghae_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    for obs in ("observable_Cumulative", "observable_ActiveCases"):
        meas = problem.measurements[problem.measurements["observableId"] == obs].sort_values("time")
        assert list(data["time"]) == list(meas["time"]) and len(meas) == 46
        np.testing.assert_allclose(data[obs], meas["measurement"], rtol=1e-12)


def test_the_fitted_parameters_are_petabs_estimated_ones(okuonghae_petab, project_modules):
    """The 14 model parameters PEtab estimates, all log10 with its bounds; the two noise parameters are profiled out."""
    problem = load_petab(okuonghae_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Okuonghae
    estimated = {k for k in table.index[table["estimate"] == 1] if not k.startswith("sd_")}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 14
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert (table["parameterScale"] == "log10").all()
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Okuonghae.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_two_profiled_sigmas(okuonghae_petab):
    """Two blocks (one sigma per observable), 92 points, 14 + 2 parameters as PEtab; the engine's NLL is the reference's score (which profiles the sigmas too)."""
    from compare_fits import score
    problem = load_petab(okuonghae_petab)
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Okuonghae", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "2 block(s), 92 points, k=14 parameters + 2 estimated sigma(s) = 16" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
    assert sc["sigma_at_bound"] == []
    assert sc["neg_log_l"] < -log_likelihood(problem, simulate_petab(problem))       # the profiled sigmas beat PEtab's nominal ones


def test_a_model_parameter_called_sigma_is_not_a_noise_parameter(okuonghae_petab):
    """``sigma`` is the rate at which the exposed become infectious here. compare_fits used to take the name for a noise parameter and left it out of the reference
    simulation, so a fit's sigma was scored at its nominal value: at the nominal point everything agreed, at a perturbed one the engine and the reference differed by 100."""
    from compare_fits import noise_names, score
    problem = load_petab(okuonghae_petab)
    assert noise_names(problem) == {"sd_Cumulative", "sd_ActiveCases"}
    nominal = nominal_values(problem)
    moved = {**nominal, "sigma": nominal["sigma"] * 3.0}
    assert abs(score(problem, moved, bounded=False)["nll"] - score(problem, nominal, bounded=False)["nll"]) > 1.0     # the parameter reaches the simulation
