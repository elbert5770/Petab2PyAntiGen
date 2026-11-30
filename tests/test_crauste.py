"""Crauste_CellSystems2017: the PyAntiGen project reproduces the PEtab problem (the T-cell response: 5 species and 12 reactions, one condition, 21 counts of four cell types with a sigma declared
on each, 12 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Crauste_CellSystems2017"
MODEL = "Crauste_CellSystems2017"
CELLS = ("Naive", "EarlyEffector", "LateEffector", "Memory", "Pathogen")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """12 reactions (the SBML's), 5 species in one compartment, 4 rules: the observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 12
    assert len(re.findall(r"^substanceOnly species \w+ in Default$", text, flags=re.M)) == 5
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == [f"observable_{c} := {c}_Default" for c in ("Naive", "EarlyEffector", "LateEffector", "Memory")]


def test_what_the_conversion_relies_on_in_the_sbml(crauste_petab):
    """The pathogen is a modifier (drives three reactions without being consumed), the squares are in the death terms, initial concentrations are 8090 (Naive) and 1 (Pathogen), the compartment
    has volume 1, the one condition has no column, the observables are the species themselves, untransformed, with a sigma given as a number in every measurement row."""
    problem = load_petab(crauste_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("default").getSize() == 1.0
    init = {s.getId(): s.getInitialConcentration() for s in model.getListOfSpecies()}
    assert init == {"Naive": 8090.0, "EarlyEffector": 0.0, "LateEffector": 0.0, "Memory": 0.0, "Pathogen": 1.0}
    assert [x.getSpecies() for x in model.getReaction("v2_v_1").getListOfModifiers()] == ["Pathogen"]
    assert "EarlyEffector^2 * mu_EE" in libsbml.formulaToL3String(model.getReaction("v4_v_3").getKineticLaw().getMath())
    assert set(problem.conditions.columns) <= {"conditionId", "conditionName"} and len(problem.conditions) == 1
    assert set(problem.observables["observableTransformation"]) == {"lin"}
    assert list(problem.observables["observableFormula"]) == ["EarlyEffector", "LateEffector", "Memory", "Naive"]
    assert problem.measurements["observableParameters"].isna().all() and (problem.measurements["noiseParameters"].astype(float) > 0).all()
    assert len(problem.measurements) == 21


def test_petab_reference_matches_the_benchmarks_own_simulations(crauste_petab):
    """All 21 rows agree to 1e-4 relative. The model is tolerance-sensitive (the pathogen collapses after day 8: EarlyEffector at day 13 is 5278 at an integrator tolerance of 1e-6, 6485.9 at
    1e-10, 6488.6 at 1e-13), so the benchmark's table and the reference differ by 2e-5 at most."""
    problem = load_petab(crauste_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 21
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-12)
    assert np.abs(rel).max() < 1e-4


def test_every_rate_equals_the_sbml_at_random_states(crauste_petab):
    """The five time derivatives equal the SBML's at random amounts and random parameters (all twelve rate laws)."""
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
    problem = load_petab(crauste_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    assert {"delta_NE", "rho_E", "mu_EE", "mu_LE", "mu_PL", "mu_P", "rho_P"} <= shared
    for _ in range(4):
        for p in sorted(shared):
            if p == "V_Default":
                continue
            v = float(10 ** rng.uniform(-3, 1))
            ref[p] = v
            mine[p] = v
        for s in CELLS:
            v = float(10 ** rng.uniform(-1, 4))
            ref[s] = v
            mine[f"{s}_Default"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in CELLS:
            assert got[f"{s}_Default"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(crauste_petab):
    """The four cell types equal PEtab's at the nominal parameters (to the reference's own tolerance, 1e-4 relative) and at a set with every parameter 30% off; the log-likelihood to 1e-6."""
    r = compare(crauste_petab, PROJECT, "Crauste")
    assert r["n"] == 21
    assert r["max_rel"] < 1e-4
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(crauste_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    # Every parameter moves by 30%, in the direction that clears the pathogen sooner: the infection is a knife edge (the pathogen grows as P^2 and blows up in finite time unless the effectors
    # clear it; at the nominal point it is cleared just in time, and PEtab's reference fails with CV_CONV_FAILURE at 10% in the other direction for 6 of the 12 parameters).
    clearing_up = {"delta_NE", "mu_LE", "mu_P", "mu_PE", "mu_PL", "rho_E"}
    pars = {k: float(np.clip(nominal[k] * (1.3 if k in clearing_up else 1 / 1.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in table.index}
    r = compare(crauste_petab, PROJECT, "Crauste", pars)
    assert r["max_rel"] < 1e-4
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-5)


def test_the_data_are_petabs_measurements_with_their_sigmas(crauste_petab):
    """8 days; a column per observable and its sigma beside it, blank where a cell type was not measured (21 numbers)."""
    problem = load_petab(crauste_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 8
    got = 0
    for row in problem.measurements.itertuples():
        line = data[data["time"] == row.time].iloc[0]
        assert line[row.observableId] == row.measurement and line[f"sigma_{row.observableId}"] == float(row.noiseParameters)
        got += 1
    assert got == 21 and int(data[[c for c in data if not c.startswith("sigma_") and c != "time"]].notna().sum().sum()) == 21


def test_the_fitted_parameters_are_petabs_estimated_ones(crauste_petab, project_modules):
    """The 12 parameters PEtab estimates, on a log10 scale, with PEtab's bounds; the start is the nominal point clipped into the bounds."""
    problem = load_petab(crauste_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Crauste, OPTIMIZATION_Crauste_lm
    estimated = set(table.index[table["estimate"] == 1])
    assert set(BOUNDS) == estimated and len(BOUNDS) == 12
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Crauste.parameter_scale == "log10"
    assert OPTIMIZATION_Crauste_lm.method == "LM"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Crauste.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(crauste_petab):
    """No sigma is estimated: 4 blocks (one a cell type), 21 points, 12 parameters; the engine's NLL is the reference's score."""
    from compare_fits import score
    problem = load_petab(crauste_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 0
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Crauste", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "4 block(s), 21 points, k=12 parameters + 0 estimated sigma(s) = 12" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
