"""Liu_IFACPapersOnLine2025: the PyAntiGen project reproduces the PEtab problem (a tumour under an oncolytic virus; seven rate rules on parameters and no reaction in the
SBML; two conditions with ten replicates at five times; noise sqrt(sigma_a^2 + (sigma_b y)^2) with both estimated; an event on the state)."""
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
PROJECT = ROOT / "problems" / "Liu_IFACPapersOnLine2025"
MODEL = "Liu_IFACPapersOnLine2025"


def test_generated_model():
    """14 reactions (growth of six kinds of cell, infection, four stage changes, lysis, release and loss of virus), 7 species in one compartment, 2 rules (the
    observable and its noise)."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 14
    assert len(re.findall(r"^substanceOnly species \w+ in Tumor$", text, flags=re.M)) == 7
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["tumor_num := U_Tumor + I_1_Tumor + I_2_Tumor + I_3_Tumor + I_4_Tumor + I_5_Tumor",
                     "sigma_tumor_num := sqrt(sigma_a^2 + (sigma_b * tumor_num)^2)"]
    assert "infection : U_Tumor + Virus_Tumor -> I_1_Tumor; psi * (Virus_Tumor/V_Tumor) * (U_Tumor/V_Tumor)" in text


def test_petab_reference_matches_the_benchmarks_own_simulations(liu_petab):
    """The reference needs two things this SBML asks of it: the variables of a RATE rule are read at every time (they are parameters, not species), and the condition's
    u_2 replaces the SBML's initial assignment ``u_2 = 1 * 1e9`` (RoadRunner re-evaluates the assignment at every reset: the control would start with the virus)."""
    problem = load_petab(liu_petab)
    sims = simulate_petab(problem)
    key = ["simulationConditionId", "time"]
    both = sims.drop_duplicates(key)[key + ["simulation"]].merge(problem.simulations.drop_duplicates(key)[key + ["simulation"]], on=key, suffixes=("", "_ref"))
    assert len(both) == 10
    assert (np.abs(both["simulation"] - both["simulation_ref"]) / both["simulation_ref"]).max() < 1e-5
    last = sims[sims["time"] == 4].drop_duplicates("simulationConditionId").set_index("simulationConditionId")["simulation"]
    assert last["ctrl"] > 3 * last["vvDD"]                      # the virus-treated tumour has shrunk, the control has not


def test_every_rate_equals_the_sbml_at_random_states(liu_petab):
    """The seven time derivatives equal the SBML's rate rules at random numbers of cells and virus and random parameters."""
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
    problem = load_petab(liu_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 7
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in ref.model.getGlobalParameterIds() and p in mine.model.getGlobalParameterIds() and p != "u_2":
                v = float(v * 10 ** rng.uniform(-0.3, 0.3))
                ref[p] = v
                mine[p] = v
        for s in species:
            sid = {"Virus": "V"}.get(s.removesuffix("_Tumor"), s.removesuffix("_Tumor"))
            v = float(10 ** rng.uniform(0, 4))
            ref[sid] = v
            mine[s] = v
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            sid = {"Virus": "V"}.get(s.removesuffix("_Tumor"), s.removesuffix("_Tumor"))
            assert got[s] == pytest.approx(ref[f"{sid}'"], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(liu_petab):
    """The tumour's cells equal PEtab's at the nominal parameters, at random ones (the noise parameters move too) and where the uninfected cells vanish (the state-triggered event is then in play)."""
    r = compare(liu_petab, PROJECT, "Liu")
    assert r["n"] == 100
    assert r["max_abs"] < 1e-6 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(liu_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in table.index}
    r = compare(liu_petab, PROJECT, "Liu", pars)
    assert r["max_abs"] < 1e-6 * float(r["table"]["simulation"].abs().max())
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])
    r = compare(liu_petab, PROJECT, "Liu", {**nominal, "psi": 1e-4})                   # the uninfected cells are gone at once
    assert r["max_abs"] < 1e-6 * float(r["table"]["simulation"].abs().max())


def test_the_data_are_petabs_measurements(liu_petab):
    problem = load_petab(liu_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements
    assert len(data) == len(meas) == 100
    for cond in ("vvDD", "ctrl"):
        a = data[data["condition"] == cond].sort_values(["time", "tumor_num"])
        b = meas[meas["simulationConditionId"] == cond].sort_values(["time", "measurement"])
        assert list(a["time"]) == list(b["time"]) and len(a) == 50
        np.testing.assert_allclose(a["tumor_num"], b["measurement"], rtol=1e-10)          # the file keeps 12 significant digits
    cond = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")["u_2"]
    assert dict(cond) == {"vvDD": 1e9, "ctrl": 0.0}


def test_the_fitted_parameters_are_petabs_estimated_ones(liu_petab, project_modules):
    problem = load_petab(liu_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Liu
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 9
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Liu.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_the_noise_fitted(liu_petab):
    """Two blocks of per-point sigmas (read from the model's own rule), 100 points, 9 parameters, no profiled sigma; the engine's NLL is the reference's."""
    from compare_fits import score
    problem = load_petab(liu_petab)
    sc = score(problem, nominal_values(problem))
    assert sc["noise_model"] == "signal"
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Liu", "--no-fit"], cwd=PROJECT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "2 block(s), 100 points, k=9 parameters + 0 estimated sigma(s) = 9" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], rel=1e-5)
    assert sc["neg_log_l"] == pytest.approx(-log_likelihood(problem, simulate_petab(problem)), abs=1e-9)
