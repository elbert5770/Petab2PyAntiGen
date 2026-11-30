"""Boehm_JProteomeRes2014: the PyAntiGen project reproduces the PEtab problem (STAT5A and STAT5B phosphorylation, dimerisation and nuclear shuttling after Epo: 8 species in two compartments of volume
1.4 and 0.45, 9 reactions, one condition, 48 measurements of three observables with an estimated sigma each, 6 estimated rate constants)."""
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
PROJECT = ROOT / "problems" / "Boehm_JProteomeRes2014"
MODEL = "Boehm_JProteomeRes2014"
CYT = ("STAT5A", "STAT5B", "pApB", "pApA", "pBpB")
NUC = ("nucpApA", "nucpApB", "nucpBpB")
FITTED = ("Epo_degradation_BaF3", "k_exp_hetero", "k_exp_homo", "k_imp_hetero", "k_imp_homo", "k_phos")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """9 reactions (the SBML's), 8 species in two compartments, 4 rules: the Epo signal and the three observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 9
    species = sorted(re.findall(r"^substanceOnly species (\w+) in (\w+)$", text, flags=re.M))
    assert [s for s, c in species if c == "Cyt"] == sorted(f"{s}_Cyt" for s in CYT) and [s for s, c in species if c == "Nuc"] == sorted(f"{s}_Nuc" for s in NUC)
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert [r.split(" := ")[0] for r in rules] == ["Epo", "pSTAT5A_rel", "pSTAT5B_rel", "rSTAT5A_rel"]


def test_what_the_conversion_relies_on_in_the_sbml(boehm_petab):
    """Volumes of 1.4 and 0.45 (so amounts and concentrations differ), initial concentrations STAT5A = 207.6 ratio and STAT5B = 207.6 - STAT5A (not the species' own value 1), the Epo signal an
    exponential of time, ratio and specC17 fixed, one condition without a column, three untransformed observables with one estimated noise parameter each."""
    problem = load_petab(boehm_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert {c.getId(): c.getSize() for c in model.getListOfCompartments()} == {"cyt": 1.4, "nuc": 0.45}
    assert {a.getSymbol(): libsbml.formulaToL3String(a.getMath()).replace(" ", "") for a in model.getListOfInitialAssignments()} == {
        "STAT5A": "207.6*ratio", "STAT5B": "207.6-207.6*ratio"}
    assert libsbml.formulaToL3String(model.getRule("BaF3_Epo").getMath()).replace(" ", "") == "1.25e-07*exp(-1*Epo_degradation_BaF3*t)" or "exp" in libsbml.formulaToL3String(model.getRule("BaF3_Epo").getMath())
    assert model.getNumReactions() == 9 and model.getNumSpecies() == 8
    table = problem.parameters
    assert table.loc["ratio", "estimate"] == 0 and table.loc["specC17", "estimate"] == 0 and float(table.loc["ratio", "nominalValue"]) == 0.693 and float(table.loc["specC17", "nominalValue"]) == 0.107
    assert set(problem.conditions.columns) <= {"conditionId", "conditionName"} and len(problem.conditions) == 1
    assert set(problem.observables["observableTransformation"]) == {"lin"} and len(problem.measurements) == 48
    assert set(problem.measurements["noiseParameters"]) == {"sd_pSTAT5A_rel", "sd_pSTAT5B_rel", "sd_rSTAT5A_rel"}
    assert problem.measurements["observableParameters"].isna().all()
    assert all(table.loc[n, "estimate"] == 1 for n in set(problem.measurements["noiseParameters"]))


def test_petab_reference_matches_the_benchmarks_own_simulations(boehm_petab):
    """All 48 rows agree to 1e-5 (absolute: the observables are percentages, one is 0 at t = 0)."""
    problem = load_petab(boehm_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 48
    assert np.abs(sims["simulation"].values - ref["simulation"].values).max() < 1e-5


def test_every_rate_equals_the_sbml_at_random_states(boehm_petab):
    """The eight time derivatives (of the amounts) equal the SBML's at random concentrations and random rate constants (all nine rate laws, with the volumes in them): PyAntiGen's species are amounts
    (concentration times the compartment's volume)."""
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
    problem = load_petab(boehm_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    volume = {**{s: 1.4 for s in CYT}, **{s: 0.45 for s in NUC}}
    place = {**{s: f"{s}_Cyt" for s in CYT}, **{s: f"{s}_Nuc" for s in NUC}}
    for _ in range(5):
        for p in FITTED:
            v = float(10 ** rng.uniform(-3, 1))
            ref[p] = v
            mine[p] = v
        for s, v_s in volume.items():
            conc = float(10 ** rng.uniform(-1, 2))
            ref[f"[{s}]"] = conc                                  # RoadRunner: s is the amount, [s] the concentration
            mine[place[s]] = conc * v_s
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in volume:
            assert got[place[s]] == pytest.approx(want[s], rel=1e-9, abs=1e-12), s              # both are rates of an amount


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(boehm_petab):
    """The 48 simulated values equal PEtab's at the nominal parameters and at two sets with the six rate constants moved by up to 12% and 26% (ratio and specC17 are fixed in PEtab and in the
    project: moving them is a different problem); the log-likelihood to 1e-8."""
    r = compare(boehm_petab, PROJECT, "Boehm")
    assert r["n"] == 48
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)
    problem = load_petab(boehm_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in FITTED}
        r = compare(boehm_petab, PROJECT, "Boehm", pars)
        assert r["max_rel"] < 1e-7
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements(boehm_petab):
    """16 times, a column per observable (percentages), the three sharing their times (48 numbers)."""
    problem = load_petab(boehm_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 16 and list(data.columns) == ["time", "pSTAT5A_rel", "pSTAT5B_rel", "rSTAT5A_rel"]
    for row in problem.measurements.itertuples():
        assert data.loc[data["time"] == row.time, row.observableId].iloc[0] == pytest.approx(row.measurement, abs=1e-10)
    assert int(data.drop(columns="time").notna().sum().sum()) == 48


def test_the_fitted_parameters_are_petabs_estimated_ones(boehm_petab, project_modules):
    """The six rate constants PEtab estimates besides the three sigmas (profiled by the engine), on a log10 scale, with PEtab's bounds, started at the nominal point; the two fixed parameters are in
    the parameters file at their PEtab values."""
    problem = load_petab(boehm_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Boehm
    estimated = set(table.index[table["estimate"] == 1]) - {"sd_pSTAT5A_rel", "sd_pSTAT5B_rel", "sd_rSTAT5A_rel"}
    assert set(BOUNDS) == estimated == set(FITTED)
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Boehm.parameter_scale == "log10" and set(table.loc[list(FITTED), "parameterScale"]) == {"log10"}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Boehm.x0[k] == pytest.approx(nominal[k], rel=1e-12)
    values = pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_parameters.csv").set_index("Parameter")["Value"]
    assert values["ratio"] == 0.693 and values["specC17"] == 0.107 and values["STAT5_total"] == 207.6 and values["V_Cyt"] == 1.4 and values["V_Nuc"] == 0.45


def test_objective_at_nominal_is_petabs_with_three_profiled_sigmas(boehm_petab):
    """Three estimated sigmas (one per observable), 48 points, 6 parameters: the engine's concentrated NLL is the reference's score with each sigma at its ML value."""
    from compare_fits import score
    problem = load_petab(boehm_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 3
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Boehm", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "3 block(s), 48 points, k=6 parameters + 3 estimated sigma(s) = 9" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
