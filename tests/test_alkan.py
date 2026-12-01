"""Alkan_SciSignal2018: the PyAntiGen project reproduces the PEtab problem (the DNA damage response of cancer cells to doxorubicin, gemcitabine and SN-38: 36 species, 96 reactions, 73 conditions that are
three drug levels (numbers), 1,733 measurements of twelve observables with a declared noise, 44 estimated parameters)."""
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
PROJECT = ROOT / "problems" / "Alkan_SciSignal2018"
MODEL = "Alkan_SciSignal2018"
DRUGS = ("Dox_level", "Gem_level", "SN38_level")
OBSERVABLES = ("CellsCasp_count", "Cells_count", "Wip1_mRNA_fold", "p21_mRNA_fold", "pATM_au", "pChk1_au", "pChk2_au", "pDNAPK_au", "pp53_au", "tp21_au", "tp53_au", "yH2AX_au")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """96 reactions (the SBML's), 36 species in one compartment, 12 rules: the observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^R\d+_\w+ : ", text, flags=re.M)) == 96
    assert len(re.findall(r"^substanceOnly species \w+ in Well$", text, flags=re.M)) == 36
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert [r.split(" := ")[0] for r in rules if r] == list(OBSERVABLES)


def test_what_the_conversion_relies_on_in_the_sbml(alkan_petab):
    """One compartment of volume 1, no rules and no events, four initial assignments (the cells' split into G1, S and G2 and the space); three drug levels as the only condition columns; twelve observables
    whose noise is a parameter that PEtab does not estimate; every observable's scale (when it has one) the only observable parameter of its rows; no pre-equilibration."""
    problem = load_petab(alkan_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getNumCompartments() == 1 and model.getCompartment(0).getSize() == 1.0
    assert model.getNumSpecies() == 36 and model.getNumReactions() == 96 and model.getNumRules() == 0 and model.getNumEvents() == 0 and model.getNumInitialAssignments() == 4
    assert {ia.getSymbol() for ia in model.getListOfInitialAssignments()} == {"Space", "Cells", "Cells_Cycle_S", "Cells_Cycle_G2"}
    cond = problem.conditions
    assert list(cond.drop(columns=["conditionId", "conditionName"], errors="ignore").columns) == list(DRUGS) and len(cond) == 73
    obs, table = problem.observables, problem.parameters
    assert list(obs.index) == sorted(OBSERVABLES)
    for name, formula in zip(obs.index, obs["noiseFormula"]):
        assert formula == f"noiseParameter1_{name}"
    meas = problem.measurements
    assert len(meas) == 1733 and meas["preequilibrationConditionId"].isna().all()
    noise = meas.groupby("observableId")["noiseParameters"].agg(lambda s: set(s))
    assert all(len(v) == 1 for v in noise)
    assert all(int(table.loc[next(iter(v)), "estimate"]) == 0 for v in noise)
    scales = meas.groupby("observableId")["observableParameters"].agg(lambda s: set(s.dropna()))
    assert all(len(v) <= 1 for v in scales) and sum(len(v) for v in scales) == 10


def test_petab_reference_matches_the_benchmarks_own_simulations(alkan_petab):
    """The reference reproduces simulations.tsv (all 1,733 values) to 1e-5 relative (the file comes from a looser solver)."""
    problem = load_petab(alkan_petab / "problem.yaml")
    sims, ref = simulate_petab(problem), problem.simulations
    keys = ["observableId", "simulationConditionId", "time"]
    a = sims.assign(k=sims.groupby(keys).cumcount())
    b = ref.assign(k=ref.groupby(keys).cumcount())
    merged = a.merge(b, on=keys + ["k"], suffixes=("_mine", "_ref"))
    assert len(merged) == 1733
    assert (np.abs(merged["simulation_mine"] - merged["simulation_ref"]) / np.maximum(np.abs(merged["simulation_ref"]), 1e-3)).max() < 1e-5


def test_every_rate_equals_the_sbml_at_random_states(alkan_petab):
    """The 36 time derivatives equal the SBML's at random concentrations and parameters (the cycle fractions init_* too), with the drug levels at 0 and above (SN-38 above 0 switches a term)."""
    import tellurium as te
    import roadrunner
    from pyantigen.generate.antimony_utils import load_antimony_files
    from antimony_modules.Oncology.dna_damage_response_Alkan_SciSignal2018 import SPECIES

    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(alkan_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    model_parameters = [p for p in pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_parameters.csv")["Parameter"] if p not in ("V_Well", "r_decay", *DRUGS) and not p.startswith("scale_")]
    assert len(model_parameters) == 49
    rng = np.random.default_rng(0)
    for i in range(8):
        for p in model_parameters:
            v = float(rng.uniform(0.2, 0.8)) if p in ("init_Cells_Cycle_G2_rel", "init_Cells_Cycle_S_rel") else float(10 ** rng.uniform(-1.5, 1.5))
            ref[p] = mine[p] = v
        for j, d in enumerate(DRUGS):
            v = float(10 ** rng.uniform(-3, 0)) if (i >> j) & 1 else 0.0
            ref[d] = mine[d] = v
        for s in SPECIES:
            v = float(10 ** rng.uniform(-3, 0))
            ref[s] = v
            mine[f"{s}_Well"] = v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in SPECIES:
            assert got[f"{s}_Well"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), (i, s)


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(alkan_petab):
    """The 1,733 simulated values equal PEtab's to 1e-9 at the nominal parameters and at a set with the 44 estimated parameters moved by up to 26%; the log-likelihood to 1e-9 relative."""
    r = compare(alkan_petab, PROJECT, "Alkan")
    assert r["n"] == 1733
    assert r["max_abs"] < 1e-9
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(alkan_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    estimated = [k for k in table.index if int(table.loc[k, "estimate"]) == 1]
    rng = np.random.default_rng(2)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.1, 0.1), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in estimated}
    r = compare(alkan_petab, PROJECT, "Alkan", pars)
    assert r["max_abs"] < 1e-9
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)


def test_the_data_and_conditions_are_petabs(alkan_petab):
    """A row per replicate and time (430) with a column per observable: the 1,733 numbers are PEtab's measurements (the k-th replicate of a time is the k-th row); the conditions table has PEtab's numbers."""
    problem = load_petab(alkan_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 430 and int(data[list(OBSERVABLES)].notna().sum().sum()) == 1733
    meas = problem.measurements.copy()
    meas["k"] = meas.groupby(["simulationConditionId", "time", "observableId"]).cumcount()
    long = data.melt(id_vars=["condition", "time"], var_name="observableId", value_name="mine").dropna()
    long["k"] = long.groupby(["condition", "time", "observableId"]).cumcount()
    merged = meas.merge(long, left_on=["simulationConditionId", "time", "observableId", "k"], right_on=["condition", "time", "observableId", "k"])
    assert len(merged) == 1733 and np.allclose(merged["measurement"], merged["mine"], rtol=1e-12, atol=0)
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore")
    assert np.allclose(mine.loc[petab.index, petab.columns].values.astype(float), petab.values.astype(float), rtol=1e-12, atol=0)


def test_the_fitted_parameters_are_petabs_estimated_ones(alkan_petab, project_modules):
    """The 44 parameters PEtab estimates (34 of the model and the ten scales of the readouts), with PEtab's bounds, all on a log10 scale, started at the nominal point; the declared sigmas are PEtab's."""
    problem = load_petab(alkan_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Alkan, OPTIMIZATION_Alkan_lm
    from Modules.Loss_config import SIGMA
    estimated = set(table.index[table["estimate"] == 1])
    assert set(BOUNDS) == estimated and len(BOUNDS) == 44
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Alkan.parameter_scale == "log10" and set(table.loc[list(BOUNDS), "parameterScale"]) == {"log10"}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        lo, hi = BOUNDS[k]
        assert OPTIMIZATION_Alkan.x0[k] == pytest.approx(min(max(nominal[k], lo), hi), rel=1e-12)
    assert OPTIMIZATION_Alkan_lm.method == "LM"
    meas = problem.measurements
    declared = meas.groupby("observableId")["noiseParameters"].first()
    assert set(SIGMA) == set(OBSERVABLES) and all(SIGMA[o] == float(table.loc[declared[o], "nominalValue"]) for o in OBSERVABLES)


def test_objective_at_nominal_is_petabs_declared_likelihood(alkan_petab):
    """Every sigma is declared (a number per observable): the engine's NLL (360 blocks, 1,733 points, 44 parameters, nothing profiled) is the reference's score."""
    from compare_fits import score
    problem = load_petab(alkan_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 0 and sc["n_sigmas"] == 12
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Alkan", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "360 block(s), 1733 points, k=44 parameters + 0 estimated sigma(s) = 44" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(float(sc["nll"]), abs=1e-2)
