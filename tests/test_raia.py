"""Raia_CancerResearch2011: the PyAntiGen project reproduces the PEtab problem (IL-13 signalling through JAK2 and STAT5 to SOCS3 and PD-L1; two
compartments of volume 100 and 10; eight observables, five with a fitted scale; noise sd_abs + sd_rel * y with both estimated)."""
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
from petab2pyantigen.reference import log_likelihood, nominal_values, noise_formula_of, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Raia_CancerResearch2011"
MODEL = "Raia_CancerResearch2011"


def test_generated_model():
    """16 reactions, 14 species in two compartments, 16 rules (eight observables and the sigma of each); every rate is PEtab's, written with its volume."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^v_\w+ : .*;", text, flags=re.M)) == 16
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 12
    assert len(re.findall(r"^substanceOnly species \w+ in Nuc$", text, flags=re.M)) == 2
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 16
    assert sum(r.startswith("sigma_observable_") for r in rules) == 8
    assert "sigma_observable_pSTAT5 := sd_pSTAT5_abs + sd_pSTAT5_rel * observable_pSTAT5" in rules
    assert "observable_pJAK2 := scaling_pJAK2 * (pJAK2_Cyt / V_Cyt)" in rules               # a concentration, not an amount


def test_petab_reference_matches_the_benchmarks_own_simulations(raia_petab):
    """All 205 rows agree."""
    problem = load_petab(raia_petab)
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    ref = problem.simulations.rename(columns={"simulationCondition": "simulationConditionId"})       # this file also leaves out "observable_"
    ref = ref.assign(observableId="observable_" + ref["observableId"]).drop_duplicates(key)[key + ["simulation"]]
    both = sims.drop_duplicates(key).merge(ref, on=key, suffixes=("", "_ref"))
    assert len(sims) == 205 and len(both) == len(sims.drop_duplicates(key))
    assert ((both["simulation"] - both["simulation_ref"]).abs() / both["simulation_ref"].abs()).max() < 1e-5


def test_the_noise_formula_is_read_with_the_signal_in_it(raia_petab):
    """``noiseParameter2 * (IL13_Rec + Rec + p_IL13_Rec)`` has the observable's own formula inside: it is the simulated value. A species that is the
    whole observable (SOCS3) must not be replaced inside a parameter's name."""
    obs = load_petab(raia_petab).observables
    assert noise_formula_of(obs.loc["observable_RecSurf"]) == "noiseParameter1_observable_RecSurf + noiseParameter2_observable_RecSurf * (__y)"
    assert noise_formula_of(obs.loc["observable_SOCS3"]) == "noiseParameter1_observable_SOCS3 + noiseParameter2_observable_SOCS3 * __y"
    assert noise_formula_of(obs.loc["observable_pJAK2"]).endswith("* (__y)")


def test_every_rate_equals_the_sbml_at_random_states(raia_petab):
    """The 14 time derivatives of the generated model equal the SBML's at random concentrations and random parameters (the SBML's species are
    concentrations in compartments of 100 and 10, ours amounts)."""
    import libsbml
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
    problem = load_petab(raia_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    doc = libsbml.readSBMLFromFile(str(problem.sbml_path))                # keep the document: a Model dangles without it
    model = doc.getModel()
    comp = {s.getId(): s.getCompartment() for s in model.getListOfSpecies()}
    size = {c.getId(): c.getSize() for c in model.getListOfCompartments()}
    name = lambda sid: f"{sid}_{emit.camel_case(comp[sid])}"                      # noqa: E731
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 14
    ref_ids = list(ref.model.getFloatingSpeciesIds())
    by_name = {name(s): s for s in ref_ids}
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.5, 0.5))
                ref[p] = v
                mine[p] = v
        mine["il13_level"] = ref["il13_level"] = float(rng.choice([0.0, 4.0, 20.0, 80.0]))
        for s in species:
            conc = float(10 ** rng.uniform(-1, 2))
            sid = by_name[s]
            ref[f"[{sid}]"] = conc                                       # concentration
            mine[s] = conc * size[comp[sid]]                             # amount
        want = dict(zip(ref_ids, ref.getRatesOfChange()))                # d(amount)/dt (RoadRunner reports amounts' rates)
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            assert got[s] == pytest.approx(want[by_name[s]], rel=1e-9, abs=1e-12), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(raia_petab):
    """Every observable equals PEtab's at the nominal parameters and at random ones (the rate constants, the scales and the noise parameters move)."""
    r = compare(raia_petab, PROJECT, "Raia")
    assert r["n"] == 205
    assert r["max_abs"] < 1e-5 * max(1.0, float(r["table"]["simulation"].abs().max()))
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(raia_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(raia_petab, PROJECT, "Raia", pars)
    assert r["max_abs"] < 1e-5 * max(1.0, float(r["table"]["simulation"].abs().max()))
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_data_are_petabs_measurements(raia_petab):
    """205 values, one per PEtab row, in a column of the observable."""
    problem = load_petab(raia_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    measured = data.drop(columns=["condition", "time"])
    assert int(measured.notna().sum().sum()) == len(problem.measurements) == 205
    assert sorted(measured.to_numpy().ravel()[~np.isnan(measured.to_numpy().ravel())]) == pytest.approx(sorted(problem.measurements["measurement"]), rel=1e-10)
    for _, row in problem.measurements.iterrows():
        sub = data[(data["condition"] == row["simulationConditionId"]) & np.isclose(data["time"], row["time"])]
        assert any(np.isclose(v, row["measurement"], rtol=1e-10) for v in sub[row["observableId"]].dropna())


def test_the_condition_table_is_the_dose_of_each_experiment(raia_petab):
    problem = load_petab(raia_petab)
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")["il13_level"]
    theirs = emit.effective_condition_values(problem)["il13_level"]
    assert dict(mine) == dict(theirs) == {"model1_data1": 0, "model1_data2": 20, "model1_data3": 4, "model1_data4": 80}


def test_the_fitted_parameters_are_petabs_estimated_ones(raia_petab, project_modules):
    """39 parameters, all log10 between 1e-5 and 1e3, started at PEtab's nominal values; the 16 noise parameters are among them (they are model
    parameters here, read by the sigma rules)."""
    problem = load_petab(raia_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Raia
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 39
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert (table["parameterScale"] == "log10").all()
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Raia.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)
    assert sum(k.startswith("sd_") for k in BOUNDS) == 16


def test_objective_at_nominal_is_petabs_with_the_sigma_of_every_point(raia_petab):
    """No sigma is profiled: 20 blocks of per-point sigmas (sd_abs + sd_rel * y, read from the model), 205 points, 39 parameters as PEtab. The engine's NLL
    is the reference's, and the reference's is PEtab's log-likelihood less the Gaussian constant."""
    from compare_fits import score
    problem = load_petab(raia_petab)
    sc = score(problem, nominal_values(problem))
    assert sc["noise_model"] == "signal"
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Raia", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "20 block(s), 205 points, k=39 parameters + 0 estimated sigma(s) = 39" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)                          # the engine prints 3 decimals
    assert sc["neg_log_l"] == pytest.approx(-log_likelihood(problem, simulate_petab(problem)), abs=1e-9)
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 205 * np.log(2 * np.pi), abs=1e-9)
