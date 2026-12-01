"""Beer_MolBioSystems2014: the PyAntiGen project reproduces the PEtab problem (the growth of a bacterial culture and the induction of a reporter by glucose: 4 species, 4 rates, a lag switch at a fitted
time; 19 conditions (strain x experiment) that name their estimated parameters; 27,132 measurements of two observables with an estimated sigma each; 70 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Beer_MolBioSystems2014"
MODEL = "Beer_MolBioSystems2014"
COLUMNS = ("Bacmax", "beta", "kdegi", "kdim", "ksyn", "tau")
SPECIES = ("Bac", "Glu", "cGlu", "Ind")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """4 rates (the SBML's reactions), 4 species in one compartment, 3 rules: the lag switch and the two observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 4
    assert len(re.findall(r"^substanceOnly species \w+ in Medium$", text, flags=re.M)) == 4
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["lag := piecewise(0, time - tau < 0, 1)", "Bacnorm := Bac_Medium", "IndconcNormRange := Ind_Medium"]


def test_what_the_conversion_relies_on_in_the_sbml(beer_petab):
    """One compartment of volume 1; the culture starts at the estimated init_Bac, glucose at 10 and the others at 0; each reaction has no reactant and is a source of one species (the SBML's way of
    writing a rate of change); the lag is a rule of time at the parameter tau. The 19 conditions name an estimated parameter for each of the six parameters: Bacmax, beta and tau of the experiment,
    kdegi, kdim and ksyn of the strain (shared by the experiments of a strain). Two observables (the culture and the reporter, untransformed) with one estimated sigma each, shared by all conditions;
    714 times, every five minutes, in each condition and observable."""
    problem = load_petab(beer_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("medium").getSize() == 1.0 and model.getNumSpecies() == 4 and model.getNumReactions() == 4
    assert {s.getId(): s.getInitialConcentration() for s in model.getListOfSpecies()} == {"Bac": 1.0, "Glu": 10.0, "cGlu": 0.0, "Ind": 0.0}
    assert libsbml.formulaToL3String(model.getInitialAssignment("Bac").getMath()) == "init_Bac"
    for reaction in model.getListOfReactions():
        assert reaction.getNumReactants() == 0 and reaction.getNumProducts() == 1
    assert libsbml.formulaToL3String(model.getRule("lag").getMath()) == "piecewise(0, (time - tau) < 0, 1)"
    cond = problem.conditions
    assert len(cond) == 19
    table = problem.parameters
    for column in COLUMNS:
        assert all(table.loc[name, "estimate"] == 1 for name in cond[column])
    strain = cond["conditionId"].str.split("_").str[0]
    for column in ("kdegi", "kdim", "ksyn"):
        assert (cond[column].values == (column + "_" + strain).values).all()
    for column in ("Bacmax", "beta", "tau"):
        assert (cond[column].values == (column + "_" + cond["conditionId"]).values).all()
    obs = problem.observables
    assert dict(zip(obs.index, obs["observableFormula"])) == {"Bacnorm": "Bac", "IndconcNormRange": "Ind"} and set(obs["observableTransformation"]) == {"lin"}
    meas = problem.measurements
    assert dict(zip(meas["observableId"], meas["noiseParameters"])) == {"Bacnorm": "sd_Bacnorm", "IndconcNormRange": "sd_IndconcNormRange"} and len(meas) == 27132
    assert sorted(set(meas["time"])) == list(range(0, 3570, 5)) and (meas.groupby(["simulationConditionId", "observableId"]).size() == 714).all()


def test_petab_reference_matches_the_benchmarks_own_simulations(beer_petab):
    """All 27,132 rows agree to 1e-6 absolute (the culture and the reporter are 0 at the start, so a relative error is meaningless: 2e-8 at most)."""
    problem = load_petab(beer_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 27132
    assert np.abs(sims["simulation"].values - ref["simulation"].values).max() < 1e-6


def test_every_rate_equals_the_sbml_at_random_states(beer_petab):
    """The four time derivatives equal the SBML's at random concentrations and parameters, with the lag switch off (tau > 0 at t = 0) and on (tau = 0): the lag rule is the same in both."""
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
    problem = load_petab(beer_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    for i in range(6):
        for p, lo, hi in (("Bacmax", -0.3, 0.3), ("beta", -3, -1), ("kdegi", -3, 0), ("kdim", -4, 1), ("ksyn", -3, 0)):
            v = float(10 ** rng.uniform(lo, hi))
            ref[p] = v
            mine[p] = v
        tau = 0.0 if i % 2 else 100.0
        ref["tau"] = tau
        mine["tau"] = tau
        for s, lo, hi in (("Bac", -3, 0), ("Glu", 0, 1), ("cGlu", -3, 0), ("Ind", -3, 0)):
            v = float(10 ** rng.uniform(lo, hi))
            ref[s] = v
            mine[f"{s}_Medium"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Medium"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), (i, s)


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(beer_petab):
    """The 27,132 simulated values equal PEtab's to 1e-7 (absolute) at the nominal parameters and at two sets with the 70 estimated parameters moved by up to 12% and 26% (each condition's Bacmax, beta,
    kdegi, kdim, ksyn and tau and the initial culture reach the model through Update_opt_parameters, the lag time among them); the log-likelihood to 1e-8 relative."""
    r = compare(beer_petab, PROJECT, "Beer")
    assert r["n"] == 27132
    assert r["max_abs"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(beer_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    estimated = [k for k in table.index if table.loc[k, "estimate"] == 1 and not k.startswith("sd_")]
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in estimated}
        r = compare(beer_petab, PROJECT, "Beer", pars)
        assert r["max_abs"] < 1e-7
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_and_conditions_are_petabs(beer_petab):
    """A row per condition and time (13,566), the two observables as columns (27,132 numbers); the conditions table has PEtab's names."""
    problem = load_petab(beer_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 19 * 714 and int(data[["Bacnorm", "IndconcNormRange"]].notna().sum().sum()) == 27132
    merged = problem.measurements.merge(data.melt(id_vars=["condition", "time"], var_name="observableId", value_name="mine"),
                                        left_on=["simulationConditionId", "time", "observableId"], right_on=["condition", "time", "observableId"])
    assert len(merged) == 27132 and (merged["measurement"] == merged["mine"]).all()
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv", dtype=str).set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore").astype(str)
    assert (mine.loc[petab.index, petab.columns].values == petab.values).all()


def test_the_fitted_parameters_are_petabs_estimated_ones(beer_petab, project_modules):
    """The 70 parameters PEtab estimates besides the two standard deviations (profiled by the engine), on a log10 scale, with PEtab's bounds (init_Bac from 1e-20), started at the nominal point."""
    problem = load_petab(beer_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Beer
    estimated = set(table.index[table["estimate"] == 1]) - {"sd_Bacnorm", "sd_IndconcNormRange"}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 70
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Beer.parameter_scale == "log10" and set(table["parameterScale"]) == {"log10"}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Beer.x0[k] == pytest.approx(nominal[k], rel=1e-12)


def test_objective_at_nominal_is_petabs_with_two_profiled_sigmas(beer_petab):
    """Two estimated sigmas (the culture's and the reporter's, each over the 19 conditions), 27,132 points, 70 parameters: the engine's concentrated NLL is the reference's score with each sigma at its ML
    value."""
    from compare_fits import score
    problem = load_petab(beer_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 2
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Beer", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "2 block(s), 27132 points, k=70 parameters + 2 estimated sigma(s) = 72" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=0.2)
