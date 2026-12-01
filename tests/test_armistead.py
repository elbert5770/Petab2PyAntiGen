"""Armistead_CellDeathDis2024: the PyAntiGen project reproduces the PEtab problem (sphingolipid metabolism in zebrafish larvae: 4 species, 8 reactions, two conditions (wild type and the Hai1a mutant) that are
a switch and four measured starting concentrations, 58 measurements of four concentrations, a noise proportional to the signal with four estimated parameters, 14 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Armistead_CellDeathDis2024"
MODEL = "Armistead_CellDeathDis2024"
SPECIES = ("Sphinga", "Cer", "Sphingo", "S1P")
ESTIMATED = ("k00", "k0", "k_d", "k1", "k2", "k3", "k4", "k5", "alpha_hai1a", "alpha_cer", "sd_Sphinga_obs", "sd_Cer_obs", "sd_Sphingo_obs", "sd_S1P_obs")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """8 reactions (the SBML's), 4 species in one compartment, 8 rules: the four observables and their noise."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^R\d_\w+ : ", text, flags=re.M)) == 8
    assert len(re.findall(r"^substanceOnly species \w+ in Cell$", text, flags=re.M)) == 4
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules[:2] == ["Sphinga_obs := Sphinga_Cell / V_Cell", "noise_Sphinga_obs := sd_Sphinga_obs * Sphinga_obs"] and len(rules) == 8


def test_what_the_conversion_relies_on_in_the_sbml(armistead_petab):
    """One compartment of volume 1, no rules, no events and no initial assignments of the species (the conditions give every starting concentration); ``S_on`` is 1 in the wild type and 0 in the mutant; four
    observables that are the species themselves, with the noise ``noiseParameter1 * <species>`` and an estimated parameter per observable; 58 measurements at time 0 and 2 (S1P only at 0), replicates
    in a row (4 or 5 per time)."""
    problem = load_petab(armistead_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("C").getSize() == 1.0 and model.getNumSpecies() == 4 and model.getNumReactions() == 8 and model.getNumRules() == 0 and model.getNumEvents() == 0
    assert model.getNumInitialAssignments() == 0
    cond = problem.conditions
    assert list(cond["S_on"]) == [1, 0] and list(cond.index) == ["wild_type", "mutant"]
    obs = problem.observables
    assert dict(zip(obs.index, obs["observableFormula"])) == {f"{s}_obs": s for s in SPECIES}
    assert all(f == f"noiseParameter1_{o}*{o[:-4]}" for o, f in zip(obs.index, obs["noiseFormula"]))
    meas = problem.measurements
    assert len(meas) == 58 and set(meas["time"]) == {0, 2} and set(meas["noiseParameters"]) == {f"sd_{s}_obs" for s in SPECIES}
    assert meas[meas["observableId"] == "S1P_obs"]["time"].eq(0).all()


def test_petab_reference_matches_the_benchmarks_own_simulations(armistead_petab):
    """The reference reproduces simulations.tsv (all 58 values) to 1e-7 relative."""
    problem = load_petab(armistead_petab / "problem.yaml")
    sims, ref = simulate_petab(problem), problem.simulations
    merged = sims.merge(ref, on=["observableId", "simulationConditionId", "time", "replicateId"], suffixes=("_mine", "_ref"))
    assert len(merged) == 58
    assert (np.abs(merged["simulation_mine"] - merged["simulation_ref"]) / merged["simulation_ref"]).max() < 1e-7


def test_every_rate_equals_the_sbml_at_random_states(armistead_petab):
    """The four time derivatives equal the SBML's at random concentrations and parameters, with the switch S_on off and on."""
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
    problem = load_petab(armistead_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    for i in range(6):
        for p in ("k00", "k0", "k1", "k2", "k3", "k4", "k5", "k_d"):
            v = float(10 ** rng.uniform(-2, 2))
            ref[p] = mine[p] = v
        for p, lo, hi in (("alpha_hai1a", 0.5, 0.999), ("alpha_cer", -0.999, -0.001)):
            ref[p] = mine[p] = float(rng.uniform(lo, hi))
        ref["S_on"] = mine["S_on"] = float(i % 2)
        for s in SPECIES:
            v = float(10 ** rng.uniform(-3, 1))
            ref[s] = v
            mine[f"{s}_Cell"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Cell"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), (i, s)


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(armistead_petab):
    """The 58 simulated values equal PEtab's to 1e-9 at the nominal parameters and at two sets with the 14 estimated parameters moved by up to 12% and 26% (the two feedback strengths included); the
    log-likelihood, which has the noise proportional to the signal in it, to 1e-9 relative."""
    r = compare(armistead_petab, PROJECT, "Armistead")
    assert r["n"] == 58
    assert r["max_abs"] < 1e-9
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(armistead_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in ESTIMATED}
        r = compare(armistead_petab, PROJECT, "Armistead", pars)
        assert r["max_abs"] < 1e-9
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)


def test_the_data_and_conditions_are_petabs(armistead_petab):
    """A row per replicate and time (18) with a column per observable: the 58 numbers are PEtab's measurements; the conditions table has PEtab's numbers."""
    problem = load_petab(armistead_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 18 and int(data[[f"{s}_obs" for s in SPECIES]].notna().sum().sum()) == 58
    meas = problem.measurements.copy()
    meas["k"] = meas.groupby(["simulationConditionId", "time", "observableId"]).cumcount()
    long = data.assign(k=data.groupby(["condition", "time"]).cumcount()).melt(id_vars=["condition", "time", "k"], var_name="observableId", value_name="mine").dropna()
    merged = meas.merge(long, left_on=["simulationConditionId", "time", "observableId", "k"], right_on=["condition", "time", "observableId", "k"])
    assert len(merged) == 58 and np.allclose(merged["measurement"], merged["mine"], rtol=1e-12, atol=0)
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore")
    assert np.allclose(mine.loc[petab.index, petab.columns].values.astype(float), petab.values.astype(float), rtol=1e-12, atol=0)


def test_the_fitted_parameters_are_petabs_estimated_ones(armistead_petab, project_modules):
    """The 14 parameters PEtab estimates (the noise proportions too: they are fitted), with PEtab's bounds, the two feedback strengths on a linear scale and the rest on log10, started at the nominal point."""
    problem = load_petab(armistead_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Armistead
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) == set(ESTIMATED)
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Armistead.parameter_scale == {k: table.loc[k, "parameterScale"] for k in BOUNDS}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        lo, hi = BOUNDS[k]
        assert OPTIMIZATION_Armistead.x0[k] == pytest.approx(min(max(nominal[k], lo), hi), rel=1e-12)


def test_objective_at_nominal_is_petabs_full_likelihood_with_fitted_noise(armistead_petab):
    """The noise is proportional to the signal and estimated, so no sigma is profiled: the engine's NLL (8 blocks, all declared by the model's noise rules, 58 points, 14 parameters) is the reference's score."""
    from compare_fits import profiled_noise, score
    problem = load_petab(armistead_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["noise_model"] == "signal" and profiled_noise(problem) == set()
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Armistead", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "8 block(s), 58 points, k=14 parameters + 0 estimated sigma(s) = 14" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(float(sc["nll"]), abs=1e-3)
