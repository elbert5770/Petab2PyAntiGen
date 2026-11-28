"""Perelson_Science1996: the PyAntiGen project reproduces the PEtab problem (HIV dynamics under a protease inhibitor; one condition, 16 measurements of
log10(virus), one estimated noise parameter, two estimated rate constants)."""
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
PROJECT = ROOT / "problems" / "Perelson_Science1996"
MODEL = "Perelson_Science1996"
OBS = "task0_model0_perelson1_V"


def test_generated_model():
    """Five reactions (the clearance of the two kinds of virion is one loop), four species in the default compartment, one log10 rule. The species V is
    called Virus: V_Default is the compartment's volume."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 5
    assert len(re.findall(r"^substanceOnly species \w+ in Default$", text, flags=re.M)) == 4
    assert "clearance_Vni : Virus_Default + Vni_Default ->; c * (Vni_Default/V_Default)" in text
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == [f"{OBS} := log10(Virus_Default)"]


def test_petab_reference_matches_the_benchmarks_own_simulations(perelson_petab):
    """The benchmark's simulations.tsv is not a simulation at parameters.tsv's nominal values (c = 2.06, delta = 0.53: the paper's) but at c = 1.8639 and
    delta = 0.6579, found by fitting the reference to it (to 6e-13 in log10), which is where the fit below ends."""
    problem = load_petab(perelson_petab)
    ref = problem.simulations.sort_values("time")["simulation"].to_numpy()
    assert not np.allclose(simulate_petab(problem).sort_values("time")["simulation"].to_numpy(), ref, rtol=1e-2)
    sims = simulate_petab(problem, {"c": 1.863925032579507, "delta": 0.6578938366759485}).sort_values("time")
    assert len(sims) == 16 == len(ref)
    np.testing.assert_allclose(sims["simulation"].to_numpy(), ref, rtol=1e-5)


def test_every_rate_equals_the_sbml_at_random_states(perelson_petab):
    """The four time derivatives equal the SBML's at random numbers and random parameters (NN, T0, K0, c, delta)."""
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
    problem = load_petab(perelson_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 4

    def sbml_id(s):
        return {"Virus": "V"}.get(s.removesuffix("_Default"), s.removesuffix("_Default"))

    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.5, 0.5))
                ref[p] = v
                mine[p] = v
        for s in species:
            v = float(10 ** rng.uniform(2, 6))
            ref[sbml_id(s)] = v
            mine[s] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            assert got[s] == pytest.approx(want[sbml_id(s)], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(perelson_petab):
    """log10(virus) equals PEtab's at the nominal parameters and at random ones (c and delta move)."""
    r = compare(perelson_petab, PROJECT, "Perelson")
    assert r["n"] == 16
    assert r["max_abs"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(perelson_petab)
    nominal = nominal_values(problem)
    rng = np.random.default_rng(1)
    pars = {k: float(nominal[k] * 10 ** rng.uniform(-0.3, 0.3)) for k in ("c", "delta")}
    r = compare(perelson_petab, PROJECT, "Perelson", pars)
    assert r["max_abs"] < 1e-6
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_data_are_the_log10_of_petabs_measurements(perelson_petab):
    problem = load_petab(perelson_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements.sort_values("time")
    assert list(data["time"]) == list(meas["time"])
    np.testing.assert_allclose(10 ** data[OBS], meas["measurement"], rtol=1e-10)


def test_the_fitted_parameters_are_petabs_estimated_ones(perelson_petab, project_modules):
    """c and delta (the noise parameter is profiled out), log10, with PEtab's bounds; NN, T0 and K0 are fixed."""
    problem = load_petab(perelson_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Perelson
    estimated = {k for k in table.index[table["estimate"] == 1] if not k.startswith("sd_")}
    assert set(BOUNDS) == estimated == {"c", "delta"}
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Perelson.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_one_profiled_sigma(perelson_petab):
    """One block of 16 points, k = 2 + 1 estimated sigma, as PEtab. PEtab's nominal sigma (1e5) is not the ML one: the engine, which profiles it, equals the
    reference's score (which profiles it too) and is below PEtab's own value at the nominal point."""
    from compare_fits import score
    problem = load_petab(perelson_petab)
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Perelson", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "1 block(s), 16 points, k=2 parameters + 1 estimated sigma(s) = 3" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
    assert sc["sigma_at_bound"] == []
    assert sc["neg_log_l"] < -log_likelihood(problem, simulate_petab(problem))       # the profiled sigma beats PEtab's nominal one
