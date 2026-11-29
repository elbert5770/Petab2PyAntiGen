"""Giordano_Nature2020: the PyAntiGen project reproduces the PEtab problem (SIDARTHE, the COVID-19 epidemic in Italy: 8 compartments and 2 counters, 14 rate constants that
change with the lockdown measures as piecewise constants of time, one condition with data, 45 days of 7 observables, 43 estimated parameters and 7 profiled sigmas)."""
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
PROJECT = ROOT / "problems" / "Giordano_Nature2020"
MODEL = "Giordano_Nature2020"
RATES = ("alpha", "beta", "gamma_", "delta", "epsilon", "zeta", "eta", "mu", "nu", "kappa", "rho", "sigma", "xi", "lam")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """13 reactions (the infection and twelve transitions), 10 species in one compartment, 21 rules: the 14 piecewise rate constants and PEtab's 7 observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 13
    assert len(re.findall(r"^substanceOnly species \w+ in Italy$", text, flags=re.M)) == 10
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 21
    assert "observable_CurrentCases := Diagnosed_Italy + Recognized_Italy + Threatened_Italy" in rules
    assert "alpha := piecewise(alpha_0, time <= t_4, alpha_4, time <= t_22, alpha_22, time <= t_28, alpha_28)" in rules


def test_what_the_conversion_relies_on_in_the_conditions_and_data(giordano_petab):
    """Only pred1 has measurements (the other four conditions are predictions); the data end at day 45, so the values that take over at day 50 (``*_50``, not estimated, what
    the conditions differ in) never act and are not in the model; pred1's values are the SBML's except mu_50 (0.08 against 0.008, also after day 50); initialTimeManual is 0."""
    import libsbml
    problem = load_petab(giordano_petab / "problem.yaml")
    assert list(problem.conditions.index) == ["pred1", "pred2", "pred3", "pred4", "pred5"]
    assert set(problem.measurements["simulationConditionId"]) == {"pred1"}
    assert problem.measurements["time"].max() == 45.0 < 50.0
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    table = problem.parameters
    differs = []
    for col in problem.conditions.columns:
        if col.endswith("_50"):
            assert col not in table.index or int(table.loc[col, "estimate"]) == 0
            if float(problem.conditions.loc["pred1", col]) != pytest.approx(model.getParameter(col).getValue()):
                differs.append(col)
    assert differs == ["mu_50"]                      # pred1 sets 0.08 where the SBML has 0.008 (a slip in the benchmark; it too acts after day 50 only)
    assert not [k for k in problem.conditions.columns if not k.endswith("_50") and k not in ("conditionId", "conditionName")]
    assert model.getParameter("initialTimeManual").getValue() == 0.0 and "initialTimeManual" not in table.index
    assert 3.99 in set(problem.measurements["time"]) and 4.0 not in set(problem.measurements["time"])         # the table's own day 4


def test_petab_reference_matches_the_benchmarks_own_simulations(giordano_petab):
    """All 313 rows agree to 1e-6 (the benchmark's own simulation is not more exact than that)."""
    problem = load_petab(giordano_petab / "problem.yaml")
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    both = sims.merge(problem.simulations[key + ["simulation"]], on=key, suffixes=("", "_ref"))
    assert len(sims) == len(both) == 313
    rel = (both["simulation"] - both["simulation_ref"]).abs() / both["simulation_ref"].abs().clip(lower=1e-300)
    assert rel.max() < 1e-6


def test_every_rate_equals_the_sbml_at_random_states_and_in_every_piece_of_time(giordano_petab):
    """The ten time derivatives equal the SBML's at random fractions of the population and random parameters, at a time inside each piece of the piecewise constants (days 2,
    10, 15, 25, 30, 40, 45: before and after each of the dates 4, 12, 22, 28 and 38)."""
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
    problem = load_petab(giordano_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 10
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    assert {"alpha_0", "theta", "tau", "lam_22"} <= shared
    for day in (2.0, 10.0, 15.0, 25.0, 30.0, 40.0, 45.0):
        for p in sorted(shared):
            if p.startswith("t_") or p == "V_Italy":
                continue
            v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5))
            ref[p] = v
            mine[p] = v
        for s in species:
            v = float(10 ** rng.uniform(-6, -1))
            mine[s] = v
            ref[s.removesuffix("_Italy")] = v
        ref.model.setTime(day)
        mine.model.setTime(day)
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            sid = s.removesuffix("_Italy")
            want = ref.getRatesOfChange()[list(ref.model.getFloatingSpeciesIds()).index(sid)]
            assert got[s] == pytest.approx(want, rel=1e-9, abs=1e-18), (day, s)


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(giordano_petab):
    """All seven observables equal PEtab's at the nominal parameters and at random ones (every rate constant moves, so every piece of the piecewise constants is tested)."""
    r = compare(giordano_petab, PROJECT, "Giordano")
    assert r["n"] == 313
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(giordano_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1 and not k.startswith("sd_")}
    r = compare(giordano_petab, PROJECT, "Giordano", pars)
    assert r["max_rel"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-7)


def test_the_data_are_petabs_measurements(giordano_petab):
    """313 values in 46 rows, one column per observable (blank: not measured; day 3.99 is in the table, not day 4)."""
    problem = load_petab(giordano_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert data.drop(columns="time").notna().sum().sum() == len(problem.measurements) == 313
    for _, row in problem.measurements.iterrows():
        got = data.loc[np.isclose(data["time"], row["time"]), row["observableId"]]
        assert len(got) == 1 and got.iloc[0] == pytest.approx(row["measurement"], rel=1e-9)


def test_the_fitted_parameters_are_petabs_estimated_ones(giordano_petab, project_modules):
    """The 43 rate constants PEtab estimates, all log10 with its bounds; the seven noise parameters are profiled out; the start is the nominal point."""
    problem = load_petab(giordano_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Giordano
    estimated = {k for k in table.index[table["estimate"] == 1] if not k.startswith("sd_")}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 43
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Giordano.parameter_scale == "log10"
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Giordano.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs_with_seven_profiled_sigmas(giordano_petab):
    """Seven blocks (one sigma per observable), 313 points, 43 + 7 parameters as PEtab; the engine's NLL is the reference's score (which profiles the sigmas too)."""
    from compare_fits import score
    problem = load_petab(giordano_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Giordano", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "7 block(s), 313 points, k=43 parameters + 7 estimated sigma(s) = 50" in proc.stdout
    assert "5 time discontinuity(ies) from 0 event(s) and 14 time-based piecewise rule(s)" in proc.stdout           # the engine finds the dates 4, 12, 22, 28, 38 itself
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
    assert sc["sigma_at_bound"] == []
