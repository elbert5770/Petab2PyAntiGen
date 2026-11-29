"""Laske_PLOSComputBiol2019: the PyAntiGen project reproduces the PEtab problem (intracellular replication of an influenza virus: 34 species, 52 reactions with
non-integer stoichiometries, COPASI aliases for constants; three conditions, 13 observables on a log or linear scale, 13 estimated parameters of which 5 are the noise)."""
import math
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
from petab2pyantigen.reference import nominal_values, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Laske_PLOSComputBiol2019"
MODEL = "Laske_PLOSComputBiol2019"
SIGMAS = ("sigma_RM5", "sigma_RV", "sigma_RC", "sigma_Vrel", "scale_sigma_FracNucInt")


def test_generated_model():
    """52 reactions (the SBML's own count), 34 species in one compartment, 52 rules (the derived constants and sums, 13 observables and the sigma of each); the
    non-integer stoichiometries are kept."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 52
    assert len(re.findall(r"^substanceOnly species \w+ in Cell$", text, flags=re.M)) == 34
    assert len((ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()) == 52
    assert "Vp_nuc_binding_of_P_M1 : Vp_nuc_Cell + 8.5 P_M1_Cell -> Vp_nuc_M1_Cell;" in text
    assert "V_end_fusion : V_end_Cell -> 8 Vp_cyt_Cell;" in text
    assert "Vp_cyt_M1_virion_release : 8 Vp_cyt_M1_Cell + 37 P_RdRp_Cell + 500 P_HA_Cell + 433 P_NP_Cell + 100 P_NA_Cell + 2932 P_M1_Cell + 40 P_M2_Cell + 157 P_NEP_Cell -> V_rel_Cell;" in text


def test_petab_reference_matches_the_benchmarks_own_simulations(laske_petab):
    """All 42 rows, including the cycloheximide condition. The SBML reads some constants through aliases (``ModelValue_80 = k_syn_P``): RoadRunner evaluates an
    alias from the parameter's original value, so the reference kept protein synthesis at 64800 where the condition sets it to 0 (the nuclear fraction came out
    52 % too high at 2 h). The reference now turns such an alias into an assignment rule."""
    problem = load_petab(laske_petab)
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    ref = problem.simulations.rename(columns={"simulationCondition": "simulationConditionId"})
    both = sims[key + ["simulation"]].merge(ref[key + ["simulation"]], on=key, suffixes=("", "_ref"))
    assert len(both) == 42
    assert (np.abs(both["simulation"] - both["simulation_ref"]) / np.abs(both["simulation_ref"])).max() < 1e-6


def test_every_rate_equals_the_sbml_at_random_states(laske_petab):
    """The 34 time derivatives of the generated model equal the SBML's at random numbers of molecules and random parameters."""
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
    from petab2pyantigen.reference import _sbml_for_conditions
    problem = load_petab(laske_petab)
    ref = roadrunner.RoadRunner(_sbml_for_conditions(problem))          # the aliases (ModelValue_N) follow the constants they read
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 34
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.3, 0.3))
                ref[p] = v
                mine[p] = v
        for s in species:
            v = float(10 ** rng.uniform(0, 3))
            ref[s.removesuffix("_Cell")] = v
            mine[s] = v
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            assert got[s] == pytest.approx(ref[f"{s.removesuffix('_Cell')}'"], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(laske_petab):
    """Every observable (on its own scale) and the log-likelihood equal PEtab's at the nominal parameters and at random ones (the aliases follow the fitted rate
    constants; the noise parameters move too)."""
    r = compare(laske_petab, PROJECT, "Laske")
    assert r["n"] == 42 and r["max_abs"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(laske_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(laske_petab, PROJECT, "Laske", pars)
    assert r["max_abs"] < 1e-6
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_noise_constants_and_offsets_are_petabs(laske_petab):
    """The nuclear fractions' noise is a constant times scale_sigma_FracNucInt (the module's FRAC_NUC_SD, read off PEtab's noise formulas); the offsets are the
    observable parameters of the rows that use them."""
    from antimony_modules.Virology.influenza_replication_Laske_PLOSComputBiol2019 import FRAC_NUC_SD
    problem = load_petab(laske_petab)
    obs, meas = problem.observables, problem.measurements
    for name, factor in FRAC_NUC_SD.items():
        assert float(str(obs.loc[name, "noiseFormula"]).split("*")[0]) == factor
    offsets = meas.groupby("observableId")["observableParameters"].first()
    assert offsets["RVSegTot"] == "vRNA_offset"
    assert all(offsets[o] == "Int_nuc_off" for o in FRAC_NUC_SD)
    from compare_fits import _noise_multipliers
    sims = simulate_petab(problem)
    mult = _noise_multipliers(problem, sims)
    assert sorted(set(round(m, 8) for m, o in zip(mult, sims["observableId"]) if o in FRAC_NUC_SD)) == sorted(round(f, 8) for f in set(FRAC_NUC_SD.values()))
    assert all(m == 1.0 for m, o in zip(mult, sims["observableId"]) if o not in FRAC_NUC_SD)


def test_the_data_and_the_conditions_are_petabs(laske_petab):
    problem = load_petab(laske_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements
    for _, row in meas.iterrows():
        sub = data[(data["condition"] == row["simulationConditionId"]) & np.isclose(data["time"], row["time"])][row["observableId"]].dropna()
        want = math.log(row["measurement"]) if str(problem.observables.loc[row["observableId"], "observableTransformation"]) == "log" else row["measurement"]
        assert len(sub) == 1 and sub.iloc[0] == pytest.approx(want, rel=1e-10)
    assert int(data.drop(columns=["condition", "time"]).notna().sum().sum()) == len(meas) == 42
    cond = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    assert cond.to_dict("index") == {"virus_infection": {"V_ex": 50.0, "k_syn_P": 64800.0}, "virus_infection_2": {"V_ex": 1.0, "k_syn_P": 64800.0},
                                     "virus_infection_3": {"V_ex": 50.0, "k_syn_P": 0.0}}


def test_the_fitted_parameters_are_petabs_estimated_ones(laske_petab, project_modules):
    problem = load_petab(laske_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Laske
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 13 and set(SIGMAS) <= set(BOUNDS)
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Laske.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_full_likelihood(laske_petab):
    """13 blocks of per-point sigmas (one per observable, read from the model's rules), 42 points, 13 parameters, the five sigmas among them: the engine's NLL is PEtab's
    likelihood with the sigmas as given (the nominal 1), and profiling them out, with the constants of the noise formulas, lowers it."""
    from compare_fits import score
    problem = load_petab(laske_petab)
    joint = score(problem, nominal_values(problem), joint=True)
    assert joint["noise_model"] == "joint"
    profiled = score(problem, nominal_values(problem))
    assert profiled["nll"] < joint["nll"] and profiled["n_estimated"] == 5
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Laske", "--no-fit"], cwd=PROJECT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "13 block(s), 42 points, k=13 parameters + 0 estimated sigma(s) = 13" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(joint["nll"], rel=1e-5)
