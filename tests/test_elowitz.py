"""Elowitz_Nature2000: the PyAntiGen project reproduces the PEtab problem (the repressilator: 8 species and 16 reactions, one condition, the fluorescence at 58 times on a log10 scale,
21 estimated parameters of which 8 are initial amounts and one is the noise sigma)."""
import math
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
PROJECT = ROOT / "problems" / "Elowitz_Nature2000"
MODEL = "Elowitz_Nature2000"
SPECIES = ("X_protein", "Y_protein", "Z_protein", "GFP", "X_mRNA", "Y_mRNA", "Z_mRNA", "GFP_mRNA")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """16 reactions (the SBML's), 8 species in one compartment, 1 rule: the log10 fluorescence."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 16
    assert len(re.findall(r"^substanceOnly species \w+ in Cell$", text, flags=re.M)) == 8
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["fluorescence := log10(background + GFP_Cell * scale)"]


def test_what_the_conversion_relies_on_in_the_sbml(elowitz_petab):
    """The SBML's sixteenth reaction makes GFP, not GFP_mRNA (so GFP_mRNA is never made); the 60 in the transcription rates is the time unit (60 s); the one condition has no column; every
    compartment has volume 1; the observable is log10-transformed with two observable parameters (background and scale) and one noise parameter."""
    problem = load_petab(elowitz_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    last = model.getReaction("v16_v_15")
    assert [x.getSpecies() for x in last.getListOfProducts()] == ["GFP"] and not list(last.getListOfReactants())
    made = {x.getSpecies() for i in range(model.getNumReactions()) for x in model.getReaction(i).getListOfProducts()}
    assert "GFP_mRNA" not in made
    law = libsbml.formulaToL3String(model.getReaction("v13_v_12").getKineticLaw().getMath())
    assert "60 * tps_repr" in law
    assert model.getCompartment("cell").getSize() == 1.0
    assert set(problem.conditions.columns) <= {"conditionId", "conditionName"} and len(problem.conditions) == 1
    assert problem.observables.loc["fluorescence", "observableTransformation"] == "log10"
    assert set(problem.measurements["observableParameters"]) == {"background;scale"} and set(problem.measurements["noiseParameters"]) == {"sigma"}


def test_petab_reference_matches_the_benchmarks_own_simulations(elowitz_petab):
    """All 58 rows agree to 1e-5 relative (the benchmark's table is in the same order; its parameter columns are on the log10 scale)."""
    problem = load_petab(elowitz_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 58
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-12)
    assert np.abs(rel).max() < 1e-5


def test_every_rate_equals_the_sbml_at_random_states(elowitz_petab):
    """The eight time derivatives equal the SBML's at random amounts and random parameters (all sixteen rate laws, the repressions and the Hill coefficient included)."""
    import roadrunner
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files

    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(elowitz_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    assert {"KM", "n_Hill", "tps_active", "tau_prot_GFP"} <= shared
    for _ in range(4):
        for p in sorted(shared):
            if p == "V_Cell":
                continue
            v = float(nominal_values(problem).get(p, ref[p]) * 10 ** rng.uniform(-0.5, 0.5))
            ref[p] = v
            mine[p] = v
        for s in SPECIES:
            v = float(10 ** rng.uniform(-3, 3))
            ref[s] = v
            mine[f"{s}_Cell"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Cell"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(elowitz_petab):
    """The log10 fluorescence equals PEtab's at the nominal parameters and at random ones (the initial amounts, the readout and every constant move)."""
    r = compare(elowitz_petab, PROJECT, "Elowitz")
    assert r["n"] == 58
    assert r["max_abs"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(elowitz_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1 and k != "sigma"}
    r = compare(elowitz_petab, PROJECT, "Elowitz", pars)
    assert r["max_abs"] < 1e-5
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-5)


def test_the_data_are_the_log10_of_petabs_measurements(elowitz_petab):
    """58 rows: the time and the log10 of the measurement (PEtab's observable is log10-transformed; the engine compares on that scale)."""
    problem = load_petab(elowitz_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements.sort_values("time")
    assert list(data["time"]) == list(meas["time"]) and len(data) == 58
    np.testing.assert_allclose(10 ** data["fluorescence"], meas["measurement"], rtol=1e-9)


def test_the_fitted_parameters_are_petabs_estimated_ones(elowitz_petab, project_modules):
    """The 20 model parameters PEtab estimates (the 21st, sigma, is profiled out), all log10 between 1e-5 and 1e3; the start is the nominal point clipped into the bounds."""
    problem = load_petab(elowitz_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Elowitz
    estimated = set(table.index[table["estimate"] == 1]) - {"sigma"}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 20
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Elowitz.parameter_scale == "log10"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Elowitz.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)


def test_objective_at_nominal_is_petabs_with_one_profiled_sigma(elowitz_petab):
    """One block of 58 points and one estimated sigma (20 + 1 parameters as PEtab); the engine's NLL is the reference's score, whose ML sigma equals PEtab's nominal one (the nominal point
    is the optimum of sigma)."""
    from compare_fits import score
    problem = load_petab(elowitz_petab / "problem.yaml")
    nominal = nominal_values(problem)
    sc = score(problem, nominal)
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Elowitz", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "1 block(s), 58 points, k=20 parameters + 1 estimated sigma(s) = 21" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
    assert sc["sigma_at_bound"] == [] and sc["sigma_ml"] == pytest.approx(nominal["sigma"], rel=1e-4)
