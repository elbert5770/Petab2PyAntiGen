"""Bachmann_MSB2011: the PyAntiGen project reproduces the PEtab problem (Epo-induced JAK2 / STAT5 signalling with CIS and SOCS3 feedbacks: 25 species in two compartments, 36 reactions; 36 conditions that are
numbers and switches; 541 measurements of 20 scaled readouts, 48 series with an offset and a scale of their own, on a log10 scale; 12 noise parameters; 113 estimated parameters and a prior)."""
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
PROJECT = ROOT / "problems" / "Bachmann_MSB2011"
MODEL = "Bachmann_MSB2011"
NUCLEAR = {"npSTAT5", *(f"CISnRNA{i}" for i in range(1, 6)), *(f"SOCS3nRNA{i}" for i in range(1, 6))}
PROFILED = {"sd_CIS_abs", "sd_CIS_au", "sd_JAK2EpoR_au", "sd_RNA_fold", "sd_SHP1_abs", "sd_SHP1_au", "sd_SOCS3_abs", "sd_SOCS3_au", "sd_STAT5_abs", "sd_pSTAT5_rel"}


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def column_of(row):
    """The rule (a readout series) that a measurement row belongs to: the observable and, from its scale parameter, the series."""
    obs, params = row["observableId"], str(row["observableParameters"])
    if params == "nan" or obs.startswith(("observable_CISRNA", "observable_SOCS3RNA")) or obs == "observable_pSTAT5B_rel":
        return obs
    return f"{obs}_{params.split(';')[-1].split('_', 2)[2]}"


def test_generated_model():
    """36 rates (the SBML's reactions), 25 species in two compartments, 57 rules: 48 readout series and the 9 noise rules of the STAT5 blots."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 36
    assert len(re.findall(r"^substanceOnly species \w+ in (Cyt|Nuc)$", text, flags=re.M)) == 25
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len([r for r in rules if r.startswith("observable_")]) == 48 and len([r for r in rules if r.startswith("noise_observable_")]) == 9
    assert "noise_observable_pSTAT5_au_socs3oe := sd_STAT5_au + SOCS3oe * sd_pSTAT5_socs3oe" in rules


def test_what_the_conversion_relies_on_in_the_sbml(bachmann_petab):
    """Two compartments of volume 0.4 and 0.275; 25 species with an initial concentration (not substance-only); no rules and no events, so every condition is a set of numbers; the 36 conditions
    set eight parameters each (Epo, ActD, CISoe, SOCS3oe and four starting values) and have no pre-equilibration; 20 observables, all log10 but pSTAT5B_rel; 541 measurements, 48 series; the
    noise of pSTAT5_au is the sum of two parameters only in the condition that over-expresses SOCS3 (model1_data12)."""
    problem = load_petab(bachmann_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getCompartment("cyt").getSize() == 0.4 and model.getCompartment("nuc").getSize() == 0.275
    assert model.getNumSpecies() == 25 and model.getNumReactions() == 36 and model.getNumRules() == 0 and model.getNumEvents() == 0
    assert not any(s.getHasOnlySubstanceUnits() for s in model.getListOfSpecies())
    assert {s.getId() for s in model.getListOfSpecies() if s.getCompartment() == "nuc"} == NUCLEAR
    cond = problem.conditions.drop(columns=["conditionName"], errors="ignore")
    assert len(cond) == 36 and "preequilibrationConditionId" not in problem.measurements or problem.measurements["preequilibrationConditionId"].isna().all()
    assert list(cond.drop(columns="conditionId", errors="ignore").columns) == ["ActD", "CISoe", "SOCS3oe", "Epo", "init_CIS_multiplier", "init_EpoRJAK2_CIS", "init_SHP1_multiplier", "init_SOCS3_multiplier"]
    assert cond.drop(columns="conditionId", errors="ignore").apply(pd.to_numeric).notna().all().all()
    obs = problem.observables
    kinds = dict(zip(obs.index, obs["observableTransformation"]))
    assert len(obs) == 20 and [o for o, k in kinds.items() if k == "lin"] == ["observable_pSTAT5B_rel"]
    meas = problem.measurements
    assert len(meas) == 541 and meas.apply(column_of, axis=1).nunique() == 48
    two = meas[meas["noiseParameters"].astype(str).str.contains("sd_pSTAT5_socs3oe")]
    assert set(two["simulationConditionId"]) == {"model1_data12"} and set(two["observableId"]) == {"observable_pSTAT5_au"}
    assert {o for o, v in zip(meas["observableId"], meas["noiseParameters"]) if str(v).startswith("sd_STAT5_au")} == {"observable_pSTAT5_au", "observable_tSTAT5_au"}


def test_petab_reference_matches_the_benchmarks_own_simulations(bachmann_petab):
    """All 541 simulated values agree with the benchmark's simulations.tsv to 1e-4 relative (the file is from a looser solver: 2.4e-5 at most; the reference's own tolerance is 1e-12)."""
    problem = load_petab(bachmann_petab / "problem.yaml")
    sims, ref = simulate_petab(problem), problem.simulations
    key = ["observableId", "simulationConditionId", "time", "observableParameters"]
    for table in (sims, ref):
        table["observableParameters"] = table["observableParameters"].astype(str)
        table["k"] = table.groupby(key).cumcount()
    merged = sims.merge(ref, on=key + ["k"], suffixes=("_mine", "_ref"))
    assert len(merged) == len(sims) == len(ref) == 541
    assert (np.abs(merged["simulation_mine"] - merged["simulation_ref"]) / np.abs(merged["simulation_ref"])).max() < 1e-4


def test_every_rate_equals_the_sbml_at_random_states(bachmann_petab):
    """The 25 time derivatives equal the SBML's at random concentrations and parameters, with the switches (ActD, CISoe, SOCS3oe) off and on."""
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
    problem = load_petab(bachmann_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    params = [p for p in ref.model.getGlobalParameterIds() if p in mine.model.getGlobalParameterIds()]
    assert len(params) == 37                                                           # the 29 model parameters and the 8 a condition sets
    for i in range(6):
        for p in params:
            v = float(10 ** rng.uniform(-1, 1))
            ref[p] = v
            mine[p] = v
        for p in ("ActD", "CISoe", "SOCS3oe"):
            ref[p] = mine[p] = float(i % 2)
        for s in ref.model.getFloatingSpeciesIds():
            comp, v = ("Nuc", 0.275) if s in NUCLEAR else ("Cyt", 0.4)
            c = float(10 ** rng.uniform(-1, 1))
            ref[f"[{s}]"] = c
            mine[f"{s}_{comp}"] = c * v
        want = dict(zip(ref.model.getFloatingSpeciesIds(), ref.getRatesOfChange()))
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s in want:
            comp = "Nuc" if s in NUCLEAR else "Cyt"
            assert got[f"{s}_{comp}"] == pytest.approx(want[s], rel=1e-9, abs=1e-12), (i, s)


def test_pyantigen_matches_petab_at_nominal_and_at_other_parameters(bachmann_petab):
    """The 541 simulated values (log10 of the readout; linear for pSTAT5B_rel) equal PEtab's to 1e-9 at the nominal parameters and at two sets with the 103 fitted parameters moved by up to 12% and
    26% (the readouts' offsets and scales, the initial concentrations through the hooks, and the rate constants); the log-likelihood to 1e-9 relative. The solver tolerance is 1e-14 / 1e-12: this
    model is stiff (rate constants from 1e-3 to 1e6) and the default 1e-10 leaves 5e-7."""
    r = compare(bachmann_petab, PROJECT, "Bachmann", column_of=column_of)
    assert r["n"] == 541
    assert r["max_abs"] < 1e-9
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)
    problem = load_petab(bachmann_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    estimated = [k for k in table.index if table.loc[k, "estimate"] == 1 and k not in PROFILED]
    assert len(estimated) == 103
    for seed, width in ((1, 0.05), (2, 0.1)):
        rng = np.random.default_rng(seed)
        pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-width, width), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"]))) for k in estimated}
        r = compare(bachmann_petab, PROJECT, "Bachmann", pars, column_of=column_of)
        assert r["max_abs"] < 1e-9
        assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-9)


def test_the_data_and_conditions_are_petabs(bachmann_petab):
    """A row per measurement (541) with the series' name in place of PEtab's observable and observable parameters; 10 ** the stored value is PEtab's measurement (the log10 readouts) and the
    conditions table has PEtab's numbers."""
    problem = load_petab(bachmann_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements.copy()
    meas["observable"] = meas.apply(column_of, axis=1)
    meas["k"] = meas.groupby(["simulationConditionId", "time", "observable"]).cumcount()
    data["k"] = data.groupby(["condition", "time", "observable"]).cumcount()
    merged = meas.merge(data, left_on=["simulationConditionId", "time", "observable", "k"], right_on=["condition", "time", "observable", "k"], suffixes=("", "_mine"))
    assert len(data) == len(merged) == 541
    back = np.where(merged["observableId"] == "observable_pSTAT5B_rel", merged["measurement_mine"], 10.0 ** merged["measurement_mine"])
    assert np.allclose(back, merged["measurement"], rtol=1e-12, atol=0)
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    petab = problem.conditions.drop(columns=["conditionId", "conditionName"], errors="ignore").astype(float)
    assert np.allclose(mine.loc[petab.index, petab.columns].values.astype(float), petab.values, rtol=1e-12, atol=0)


def test_the_fitted_parameters_are_petabs_estimated_ones(bachmann_petab, project_modules):
    """The 103 parameters the engine fits: PEtab's 113 estimated ones less the ten noise parameters it profiles, with PEtab's bounds, on a log10 scale, started at the nominal point; and PEtab's one
    prior (a normal prior on log10 init_EpoRJAK2)."""
    problem = load_petab(bachmann_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, GRADIENT, OPTIMIZATION_Bachmann
    estimated = set(table.index[table["estimate"] == 1])
    assert len(estimated) == 113 and set(BOUNDS) == estimated - PROFILED and len(BOUNDS) == 103
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert OPTIMIZATION_Bachmann.parameter_scale == "log10" and set(table["parameterScale"]) == {"log10"}
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Bachmann.x0[k] == pytest.approx(nominal[k], rel=1e-12)
    mean, sd = (float(v) for v in table.loc["init_EpoRJAK2", "objectivePriorParameters"].split(";"))
    assert table.loc["init_EpoRJAK2", "objectivePriorType"] == "parameterScaleNormal" and table["objectivePriorType"].notna().sum() == 1
    assert GRADIENT["priors"] == [{"param": "init_EpoRJAK2", "ref": pytest.approx(10 ** mean, rel=1e-12), "sigma": sd, "side": "both"}]


def test_objective_at_nominal_is_petabs_with_ten_profiled_sigmas(bachmann_petab):
    """The score profiles ten noise parameters (the whole noise of their rows, none in a sum) and takes the formulas of the others (sd_STAT5_au, and with sd_pSTAT5_socs3oe in one condition) at the fitted
    values; the engine's concentrated NLL is that score: 19 blocks (ten pools and nine declared series), 541 points, 103 parameters + 10 sigmas."""
    from compare_fits import profiled_noise, score
    problem = load_petab(bachmann_petab / "problem.yaml")
    assert profiled_noise(problem) == PROFILED
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 10 and sc["noise_model"] == "mixed"
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Bachmann", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "19 block(s), 541 points, k=103 parameters + 10 estimated sigma(s) = 113" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(float(sc["nll"]), abs=0.01)
