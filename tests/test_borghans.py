"""Borghans_BiophysChem1997: the PyAntiGen project reproduces the PEtab problem (an IP3-driven calcium oscillator: 3 species in 3 compartments, 8 reactions, one condition, 111 measurements of one
log10-transformed observable with an estimated sigma, 22 estimated parameters of which three are initial amounts)."""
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
PROJECT = ROOT / "problems" / "Borghans_BiophysChem1997"
MODEL = "Borghans_BiophysChem1997"
SPECIES = {"Z_state": "Z_state_Cytosol", "Y_state": "Y_state_Intravesicular", "A_state": "A_state_Cytosol"}


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """8 reactions (the SBML's), 3 species in two compartments, one rule: the observable."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 8
    assert sorted(re.findall(r"^substanceOnly species (\w+) in (\w+)$", text, flags=re.M)) == [
        ("A_state_Cytosol", "Cytosol"), ("Y_state_Intravesicular", "Intravesicular"), ("Z_state_Cytosol", "Cytosol")]
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["Ca := log10(offset + Z_state_Cytosol * scale)"]


def test_what_the_conversion_relies_on_in_the_sbml(borghans_petab):
    """Three compartments of volume 1 (so the amounts are the concentrations the rates are written in; the extracellular one holds no species), initial amounts that are the three estimated
    parameters, one condition without a column, a log10-transformed observable with normal noise whose one noise parameter is estimated and whose offset and scale are estimated."""
    problem = load_petab(borghans_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert {c.getId(): c.getSize() for c in model.getListOfCompartments()} == {"extracellular": 1.0, "cytosol": 1.0, "intravesicular": 1.0}
    assert {s.getId(): s.getCompartment() for s in model.getListOfSpecies()} == {"Z_state": "cytosol", "Y_state": "intravesicular", "A_state": "cytosol"}
    assert {a.getSymbol(): libsbml.formulaToL3String(a.getMath()) for a in model.getListOfInitialAssignments()} == {
        "Z_state": "init_Z_state", "Y_state": "init_Y_state", "A_state": "init_A_state"}
    assert model.getNumReactions() == 8 and model.getNumRules() == 0
    assert set(problem.conditions.columns) <= {"conditionId", "conditionName"} and len(problem.conditions) == 1
    obs = problem.observables.loc["Ca"]
    assert obs["observableFormula"] == "observableParameter1_Ca + Z_state * observableParameter2_Ca" and obs["observableTransformation"] == "log10"
    assert set(problem.measurements["observableParameters"]) == {"offset;scale"} and set(problem.measurements["noiseParameters"]) == {"sigma"} and len(problem.measurements) == 111
    assert problem.measurements["time"].is_unique
    table = problem.parameters
    assert all(table.loc[n, "estimate"] == 1 for n in ("sigma", "offset", "scale", "init_Z_state", "init_Y_state", "init_A_state"))


def test_petab_reference_matches_the_benchmarks_own_simulations(borghans_petab):
    """All 111 rows agree to 1e-4 relative (the benchmark's table is at its own, looser tolerance: 4.1e-5 at most)."""
    problem = load_petab(borghans_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 111
    rel = (sims["simulation"].values - ref["simulation"].values) / np.abs(ref["simulation"].values)
    assert np.abs(rel).max() < 1e-4


def test_every_rate_equals_the_sbml_at_random_states(borghans_petab):
    """The three time derivatives equal the SBML's at random amounts and random parameters (all eight rate laws)."""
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
    problem = load_petab(borghans_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    params = ["K2", "K_par", "Ka", "Kd", "Kf", "Kp", "Ky", "Kz", "Vd", "Vm2", "Vm3", "Vp", "beta_par", "epsilon_par", "n_par", "v0", "v1"]
    assert set(params) <= set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(5):
        for p in params:
            v = float(10 ** rng.uniform(-1, 1.5)) if p != "n_par" else float(rng.uniform(1, 5))
            ref[p] = v
            mine[p] = v
        for theirs, ours in SPECIES.items():
            v = float(10 ** rng.uniform(-1, 0.5))
            ref[theirs] = v
            mine[ours] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for theirs, ours in SPECIES.items():
            assert got[ours] == pytest.approx(want[theirs], rel=1e-10, abs=1e-12), theirs


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(borghans_petab):
    """The 111 simulated values (the log10 observable) equal PEtab's at the nominal parameters and at two sets with every parameter moved by up to 12% and 26% (the initial amounts included, which reach
    the model through Update_opt_parameters). The oscillator is tolerance-sensitive: the engine integrates to rtol 1e-12 / atol 1e-14 and agrees to 1e-9 relative; at its default 1e-10 it was 2e-6 off."""
    r = compare(borghans_petab, PROJECT, "Borghans")
    assert r["n"] == 111
    assert r["max_rel"] < 1e-9
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(borghans_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(v * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k, v in nominal.items()}
        r = compare(borghans_petab, PROJECT, "Borghans", pars)
        assert r["max_rel"] < 1e-8
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)


def test_the_data_are_the_log10_of_petabs_measurements(borghans_petab):
    """111 times; the column Ca holds log10 of PEtab's measurement (the engine compares the model's log10 rule with it)."""
    problem = load_petab(borghans_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 111 and list(data.columns) == ["time", "Ca"]
    merged = problem.measurements.merge(data, on="time")
    assert len(merged) == 111
    assert np.allclose(10 ** merged["Ca"].values, merged["measurement"].values, rtol=1e-12)


def test_the_fitted_parameters_are_petabs_estimated_ones(borghans_petab, project_modules):
    """The 22 parameters PEtab estimates besides sigma (which the engine profiles out): 19 on a log10 scale, the three initial amounts on a linear one, with PEtab's bounds, started at the nominal
    point."""
    problem = load_petab(borghans_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, LINEAR, OPTIMIZATION_Borghans
    estimated = set(table.index[table["estimate"] == 1]) - {"sigma"}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 22
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert {k for k in BOUNDS if table.loc[k, "parameterScale"] == "lin"} == set(LINEAR)
    assert OPTIMIZATION_Borghans.parameter_scale == {k: "lin" if k in LINEAR else "log10" for k in BOUNDS}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Borghans.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)


def test_objective_at_nominal_is_petabs_with_one_profiled_sigma(borghans_petab):
    """One estimated sigma (profiled), 111 points, 22 parameters: the engine's concentrated NLL is the reference's score with sigma at its ML value (the log10 Jacobian is a constant of the data and is
    in neither)."""
    from compare_fits import score
    problem = load_petab(borghans_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 1
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Borghans", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "1 block(s), 111 points, k=22 parameters + 1 estimated sigma(s) = 23" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
