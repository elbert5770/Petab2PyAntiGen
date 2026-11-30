"""Bruno_JExpBot2016: the PyAntiGen project reproduces the PEtab problem (the cleavage of beta-carotene and its products: 7 species and 6 reactions, six conditions that each feed one substrate,
77 measurements of five observables with a declared sigma each, 13 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Bruno_JExpBot2016"
MODEL = "Bruno_JExpBot2016"
SPECIES = ("bcar", "bcry", "b10", "bio", "ohb10", "ohbio", "zea")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """6 reactions (the SBML's), 7 species in one compartment, 5 rules: the observables that have measurements (obio has none)."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 6
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 7
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["ob10 := b10_Cyt", "obcar := bcar_Cyt", "obcry := bcry_Cyt", "oohb10 := ohb10_Cyt", "ozea := zea_Cyt"]


def test_what_the_conversion_relies_on_in_the_sbml(bruno_petab):
    """First-order steps with a multiplier each (rate = cyt * substrate * k * k_multiplier), a compartment of volume 1, initial amounts that are the parameters init_<species> (not the species'
    own initial concentration), and observables that are the species themselves, untransformed; obio has no measurement; every sigma is a number in its measurement row."""
    problem = load_petab(bruno_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("cyt").getSize() == 1.0 and model.getNumReactions() == 6 and model.getNumSpecies() == 7
    assert {a.getSymbol(): libsbml.formulaToL3String(a.getMath()) for a in model.getListOfInitialAssignments()} == {
        "bcar": "init_bcar", "b10": "init_b10", "bcry": "init_bcry", "ohb10": "init_ohb10", "zea": "init_zea"}
    expect = {"v1_ReactionName": ("bcar", "kb1"), "v2_ReactionName": ("b10", "kb2"), "v3_ReactionName": ("bcry", "kc1"),
              "v4_ReactionName": ("bcry", "kc2"), "v5_ReactionName": ("ohb10", "kc4"), "v6_ReactionName": ("zea", "k5")}
    for rid, (substrate, k) in expect.items():
        law = model.getReaction(rid).getKineticLaw()
        assert sorted(libsbml.formulaToL3String(law.getMath()).replace(" ", "").split("*")) == sorted(["cyt", substrate, k, f"{k}_multiplier"]), rid
        assert [r.getSpecies() for r in model.getReaction(rid).getListOfReactants()] == [substrate]
    obs = problem.observables
    assert dict(zip(obs.index, obs["observableFormula"])) == {"ob10": "b10", "obcar": "bcar", "obcry": "bcry", "obio": "bio", "oohb10": "ohb10", "ozea": "zea"}
    assert not (set(obs["observableTransformation"].dropna()) - {"lin"})
    assert "obio" not in set(problem.measurements["observableId"])
    assert (problem.measurements["noiseParameters"].astype(float) > 0).all() and len(problem.measurements) == 77
    cond = problem.conditions
    assert len(cond) == 6 and set(cond.loc["model1_data3", ["k5_multiplier", "kb1_multiplier", "kb2_multiplier", "kc1_multiplier", "kc2_multiplier", "kc4_multiplier"]]) == {"szea"}


def test_petab_reference_matches_the_benchmarks_own_simulations(bruno_petab):
    """All 77 rows agree to 1e-5 relative (the benchmark's own table is at a looser tolerance: 2.4e-6 at most)."""
    problem = load_petab(bruno_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 77
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-12)
    assert np.abs(rel).max() < 1e-5


def test_every_rate_equals_the_sbml_at_random_states(bruno_petab):
    """The seven time derivatives equal the SBML's at random amounts, random rate constants and random multipliers (all six rate laws)."""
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
    problem = load_petab(bruno_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    assert {"kb1", "kb2", "kc1", "kc2", "kc4", "k5", "kb1_multiplier", "k5_multiplier"} <= shared
    for _ in range(4):
        for p in sorted(shared):
            if p == "V_Cyt":
                continue
            v = float(10 ** rng.uniform(-2, 1))
            ref[p] = v
            mine[p] = v
        for s in SPECIES:
            v = float(10 ** rng.uniform(-1, 1))
            ref[s] = v
            mine[f"{s}_Cyt"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Cyt"] == pytest.approx(want[s], rel=1e-10, abs=1e-14), s


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(bruno_petab):
    """The 77 simulated values equal PEtab's at the nominal parameters and at a set where every parameter is moved (the conditions' own amounts and szea included: they reach the model through
    Update_opt_parameters, not through the SBML); the log-likelihood to 1e-7."""
    r = compare(bruno_petab, PROJECT, "Bruno")
    assert r["n"] == 77
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-6)
    problem = load_petab(bruno_petab / "problem.yaml")
    nominal = nominal_values(problem)
    rng = np.random.default_rng(1)
    pars = {k: float(v * 10 ** rng.uniform(-0.4, 0.4)) for k, v in nominal.items()}
    r = compare(bruno_petab, PROJECT, "Bruno", pars)
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements_with_their_sigmas(bruno_petab):
    """One row per condition and time, a column per observable and its sigma beside it, blank where the observable was not measured in the condition (77 numbers)."""
    problem = load_petab(bruno_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 42
    for row in problem.measurements.itertuples():
        line = data[(data["condition"] == row.simulationConditionId) & (data["time"] == row.time)].iloc[0]
        assert line[row.observableId] == row.measurement and line[f"sigma_{row.observableId}"] == float(row.noiseParameters)
    assert int(data[["ob10", "obcar", "obcry", "oohb10", "ozea"]].notna().sum().sum()) == 77


def test_the_conditions_are_petabs(bruno_petab):
    """The conditions table has PEtab's numbers and names; a name is an estimated parameter."""
    problem = load_petab(bruno_petab / "problem.yaml")
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv", dtype=str).set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore").astype(str)
    assert (mine.loc[petab.index, petab.columns].values == petab.values).all()
    table = problem.parameters
    names = {v for v in mine.values.ravel() if not re.fullmatch(r"[\d.]+", v)}
    assert names == {"init_b10_1", "init_bcar1", "init_bcar2", "init_bcry_1", "init_ohb10_1", "init_zea_1", "szea"} and all(table.loc[n, "estimate"] == 1 for n in names)


def test_the_fitted_parameters_are_petabs_estimated_ones(bruno_petab, project_modules):
    """The 13 parameters PEtab estimates, on a log10 scale, with PEtab's bounds, started at the nominal point."""
    problem = load_petab(bruno_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Bruno, OPTIMIZATION_Bruno_lm
    estimated = set(table.index[table["estimate"] == 1])
    assert set(BOUNDS) == estimated and len(BOUNDS) == 13
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Bruno.parameter_scale == "log10"
    assert OPTIMIZATION_Bruno_lm.method == "LM"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Bruno.x0[k] == pytest.approx(nominal[k], rel=1e-12)


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(bruno_petab):
    """No sigma is estimated: 11 blocks (a condition and an observable measured in it), 77 points, 13 parameters; the engine's NLL is the reference's score."""
    from compare_fits import score
    problem = load_petab(bruno_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 0
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Bruno", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "11 block(s), 77 points, k=13 parameters + 0 estimated sigma(s) = 13" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
