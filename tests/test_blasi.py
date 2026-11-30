"""Blasi_CellSystems2016: the PyAntiGen project reproduces the PEtab problem (the acetylation of the four lysines of histone H4 as a network of 16 states and 32 reversible edges; one condition, 252
steady-state measurements (time = inf) of 15 log-transformed observables with one estimated sigma, 8 estimated rates)."""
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
PROJECT = ROOT / "problems" / "Blasi_CellSystems2016"
MODEL = "Blasi_CellSystems2016"
FITTED = ("a_basal", "a_k8", "a_k5_k5k12", "a_k12_k5k12", "a_k16_k12k16", "a_k5k12_k5k8k12", "a_k12k16_k8k12k16", "a_k8k12k16_4ac")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def _module():
    sys.path.insert(0, str(ROOT))
    from antimony_modules.Histone import h4_acetylation_Blasi_CellSystems2016 as module
    return module


def test_generated_model():
    """32 reactions (the SBML's), 16 species in one compartment, 15 rules: the measured states."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 32
    assert len(re.findall(r"^substanceOnly species \w+ in Default$", text, flags=re.M)) == 16
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 15 and all(re.fullmatch(r"observable_\w+ := log\(x_\w+_Default\)", r) for r in rules)


def test_the_reaction_table_is_the_sbmls(blasi_petab):
    """Each of the 32 edges of the module is a reaction of the SBML with the same source, target and rate law ``a * x_from - d * x_to``, with a as the module says (seven edges have their own, the
    other 25 are assignment rules ``a_... := a_basal`` in the SBML)."""
    module = _module()
    problem = load_petab(blasi_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    rules = {model.getRule(i).getVariable(): libsbml.formulaToL3String(model.getRule(i).getMath()) for i in range(model.getNumRules())}
    sbml = {}
    for reaction in model.getListOfReactions():
        src = reaction.getReactant(0).getSpecies()[2:]
        dst = reaction.getProduct(0).getSpecies()[2:]
        a = re.fullmatch(r"(\w+) \* x_\w+ - d \* x_\w+", libsbml.formulaToL3String(reaction.getKineticLaw().getMath())).group(1)
        assert libsbml.formulaToL3String(reaction.getKineticLaw().getMath()) == f"{a} * x_{src} - d * x_{dst}"
        sbml[(src, dst)] = rules.get(a, a)
    assert len(sbml) == 32
    assert sbml == {edge: module.rate_name(edge) for edge in module.edges()}
    assert sorted(set(module.rate_name(e) for e in module.edges())) == sorted(set(FITTED) - {"a_basal"} | {"a_basal"}) and sum(module.rate_name(e) == "a_basal" for e in module.edges()) == 25


def test_what_the_conversion_relies_on_in_the_sbml(blasi_petab):
    """One compartment of volume 1, the empty state starts at 1 and the rest at 0, one condition without a column, every measurement at time = inf with the one noise parameter sigma, observables that
    are the states themselves and log-transformed, the deacetylation rate d fixed at 1, 18 replicates (12 for three states) and no measurement of ``k5k16``."""
    problem = load_petab(blasi_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("default").getSize() == 1.0
    assert {s.getId(): s.getInitialConcentration() for s in model.getListOfSpecies() if s.getInitialConcentration()} == {"x_0ac": 1.0}
    assert set(problem.conditions.columns) <= {"conditionId", "conditionName"} and len(problem.conditions) == 1
    meas = problem.measurements
    assert set(meas["time"].astype(str)) == {"inf"} and set(meas["noiseParameters"]) == {"sigma"} and len(meas) == 252 and meas["observableParameters"].isna().all()
    obs = problem.observables
    assert set(obs["observableTransformation"]) == {"log"} and all(obs.loc[o, "observableFormula"] == "x_" + o[len("observable_"):] for o in obs.index)
    counts = meas.groupby("observableId").size()
    assert set(counts) == {12, 18} and (counts == 12).sum() == 3 and "observable_k5k16" not in counts.index
    table = problem.parameters
    assert table.loc["d", "estimate"] == 0 and float(table.loc["d", "nominalValue"]) == 1.0 and table.loc["sigma", "estimate"] == 1


def test_petab_reference_reads_a_measurement_at_infinity_as_the_steady_state(blasi_petab):
    """``simulate_petab`` brings the model to its steady state for a measurement at time = inf; the 15 observables agree with the benchmark's `simulations.tsv` (one value per observable) to 1e-6."""
    problem = load_petab(blasi_petab / "problem.yaml")
    sims = simulate_petab(problem)
    assert len(sims) == 252
    mine = sims.groupby("observableId")["simulation"].first()
    theirs = problem.simulations.groupby("observableId")["simulation"].first().loc[mine.index]
    assert np.abs((mine - theirs) / theirs).max() < 1e-6
    assert sims.groupby("observableId")["simulation"].nunique().max() == 1                   # the replicates of an observable are one simulated value
    assert sum(sims.groupby("observableId")["simulation"].first()) < 1.0 + 1e-6               # fractions of H4: they sum to 1 over all 16 states (15 are measured)


def test_every_rate_equals_the_sbml_at_random_states(blasi_petab):
    """The sixteen time derivatives equal the SBML's at random fractions and random rates (all 32 edges, the assignment rules of the other rates included)."""
    import tellurium as te
    import roadrunner
    from pyantigen.generate.antimony_utils import load_antimony_files

    module = _module()
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(blasi_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    for _ in range(5):
        for p in (*FITTED, "d"):
            v = float(10 ** rng.uniform(-2, 1))
            ref[p] = v
            mine[p] = v
        for state in module.states():
            v = float(rng.uniform(0.01, 1))
            ref[f"x_{state}"] = v
            mine[f"x_{state}_Default"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for state in module.states():
            assert got[f"x_{state}_Default"] == pytest.approx(want[f"x_{state}"], rel=1e-10, abs=1e-12), state


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(blasi_petab):
    """The 252 simulated values (log of the steady-state fractions) equal PEtab's at the nominal parameters, at two sets with the eight rates moved by up to 12% and 26%, and with the basal rate 1e4
    times smaller (the steady state is then another one); the log-likelihood to 1e-8. The project reads the model at T_STEADY = 1e5, PEtab at infinity."""
    r = compare(blasi_petab, PROJECT, "Blasi")
    assert r["n"] == 252
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(blasi_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    sets = []
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        sets.append({k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in FITTED})
    sets.append({"a_basal": nominal["a_basal"] / 1e4})
    for pars in sets:
        r = compare(blasi_petab, PROJECT, "Blasi", pars)
        assert r["max_rel"] < 1e-7
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)


def test_the_data_are_the_log_of_petabs_measurements(blasi_petab, project_modules):
    """18 rows at the time the model is read at (the solver's T_STEADY); a column per measured state holding the natural log of PEtab's replicates, in PEtab's order, blank beyond the 12th for the
    three states that have 12."""
    problem = load_petab(blasi_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Solver_settings import T_STEADY
    assert len(data) == 18 and set(data["time"]) == {T_STEADY}
    for obs, rows in problem.measurements.groupby("observableId", sort=False):
        assert np.allclose(np.exp(data[obs].dropna().values), rows["measurement"].values, rtol=1e-12) and data[obs].notna().sum() == len(rows)
    assert int(data.drop(columns="time").notna().sum().sum()) == 252


def test_the_fitted_parameters_are_petabs_estimated_ones(blasi_petab, project_modules):
    """The eight acetylation rates PEtab estimates besides sigma (profiled by the engine), on a log10 scale, with PEtab's bounds (1e-12 to 1e3), started at the nominal point; d is in the parameters file
    at its fixed value."""
    problem = load_petab(blasi_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Blasi
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) - {"sigma"} == set(FITTED)
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Blasi.parameter_scale == "log10"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Blasi.x0[k] == pytest.approx(nominal[k], rel=1e-12)
    values = pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_parameters.csv").set_index("Parameter")["Value"]
    assert values["d"] == 1.0 and values["V_Default"] == 1.0


def test_objective_at_nominal_is_petabs_with_one_profiled_sigma(blasi_petab):
    """One estimated sigma shared by the 15 observables, 252 points, 8 parameters: the engine's concentrated NLL is the reference's score with sigma at its ML value (0.253, not the 0.1 of the table)."""
    from compare_fits import score
    problem = load_petab(blasi_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 1
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Blasi", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "1 block(s), 252 points, k=8 parameters + 1 estimated sigma(s) = 9" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
