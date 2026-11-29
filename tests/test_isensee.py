"""Isensee_JCB2018: the PyAntiGen project reproduces the PEtab problem (cAMP signalling to PKA in sensory neurons: 25 species and 43 reactions in the SBML, 35 and 21 here; one
pre-equilibration, 123 conditions that switch inputs on at their own times, 687 measurements of three observables, 46 estimated parameters)."""
import math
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
from petab2pyantigen.reference import nominal_values, prior_terms, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Isensee_JCB2018"
MODEL = "Isensee_JCB2018"
DEAD_SPECIES = ("pAC", "pAC_Fsk", "pPDE")
ZERO_PARAMETERS = ("kp_AC", "kdp_AC", "xi_pAC", "xi_pPDE", "kf_PDE_Csub", "KD_PDE_Csub")


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def _column(row):
    """The module's observable of a PEtab measurement: one per dataset (told apart by the row's observableParameters)."""
    op = row["observableParameters"]
    if row["observableId"] == "pRII_Microscopy":
        return "pRII_Microscopy_" + op[len("s_pRII_"):]
    if row["observableId"] == "Calpha_Microscopy":
        return "Calpha_Microscopy_" + op[len("s_Calpha_"):]
    return "pRII_Western"


def _sbml(petab):
    return libsbml.readSBMLFromFile(str(petab / "model.xml")).getModel()


def test_generated_model():
    """35 reactions (the SBML's 43 less the eight of the phosphorylated adenylyl cyclase and PDE), 21 species in one compartment, 13 rules: the pRII signal, the five
    observables with their datasets, and the sigma of each."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    names = re.findall(r"^(\w+) : .*;", text, flags=re.M)
    assert len(names) == len(set(names)) == 35
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 21
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 13
    assert sum(r.startswith("noise_") for r in rules) == 6


def test_what_the_conversion_relies_on_in_the_model(isensee_petab):
    """What is not in the PyAntiGen model, and why. The phosphorylated adenylyl cyclase (pAC, pAC_Fsk) and PDE (pPDE) start at 0 and the only reactions that make them have a rate
    constant that is 0 (kp_AC, kf_PDE_Csub): the eight reactions that touch them never run, and PDE, which only they change, is constant (a parameter, 1). 4-ABnOH is a condition
    column that no rate law and no observable reads. Three parameters (AC_total, PDE_total, RII2_total) are declared and read by nothing. Every compartment has volume 1."""
    m = _sbml(isensee_petab)
    problem = load_petab(isensee_petab / "problem.yaml")
    for p in ZERO_PARAMETERS:
        assert m.getParameter(p).getValue() == 0.0 and p not in problem.parameters.index
    for s in DEAD_SPECIES:
        assert m.getSpecies(s).getInitialConcentration() == 0.0
    assert m.getSpecies("PDE").getInitialConcentration() == 1.0
    assert [m.getCompartment(i).getSize() for i in range(m.getNumCompartments())] == [1.0, 1.0, 1.0]
    assert {m.getSpecies(i).getCompartment() for i in range(m.getNumSpecies())} == {"cyt"}
    touching = []
    for i in range(m.getNumReactions()):
        r = m.getReaction(i)
        on = {x.getSpecies() for x in list(r.getListOfReactants()) + list(r.getListOfProducts())}
        law = libsbml.formulaToL3String(r.getKineticLaw().getMath())
        if on & set(DEAD_SPECIES) or "PDE" in on:
            touching.append(r.getId())
            # either it is a way in (a rate constant that is 0) or it starts from a species that is never made
            reactants = {x.getSpecies() for x in r.getListOfReactants()}
            assert any(p in law for p in ZERO_PARAMETERS) or reactants <= set(DEAD_SPECIES)
    assert sorted(re.match(r"v(\d+)_", t).group(1) for t in touching) == sorted(str(k) for k in (8, 9, 10, 11, 12, 13, 42, 43))
    laws = " ".join(libsbml.formulaToL3String(m.getReaction(i).getKineticLaw().getMath()) for i in range(m.getNumReactions()))
    laws += " ".join(libsbml.formulaToL3String(m.getRule(i).getMath()) for i in range(m.getNumRules()) if m.getRule(i).getVariable() != "fourABnOH")
    laws += " ".join(str(f) for f in problem.observables["observableFormula"]) + " ".join(str(f) for f in problem.observables["noiseFormula"])
    for unused in ("fourABnOH", "AC_total", "PDE_total", "RII2_total"):
        assert unused not in laws


def test_what_the_conversion_relies_on_in_the_conditions(isensee_petab):
    """Every measurement is pre-equilibrated in the same condition, which has every input off; each simulation condition has measurements of one observable and one dataset;
    IBMX and H89 are on from the start (their times are 0); the other times are the positive ones the events use."""
    problem = load_petab(isensee_petab / "problem.yaml")
    c, m = problem.conditions, problem.measurements
    assert set(m["preequilibrationConditionId"]) == {"model1_data49"}
    assert (c.drop(columns=[k for k in ("conditionId", "conditionName") if k in c.columns]).loc["model1_data49"].astype(float) == 0).all()
    assert m["simulationConditionId"].nunique() == 123
    per = m.assign(col=m.apply(_column, axis=1)).groupby("simulationConditionId")["col"].nunique()
    assert (per == 1).all()
    assert (c["H89_time"] == 0).all() and (c["IBMX_time"] == 0).all()
    out = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    assert len(out) == 123 and not [k for k in out.columns if "fourABnOH" in k]
    pd.testing.assert_frame_equal(out, c.loc[out.index, out.columns].astype(float), check_dtype=False, check_names=False)


def test_petab_reference_matches_the_benchmarks_own_simulations(isensee_petab):
    """All 687 rows agree to 1e-8. Two things the reference had to learn here: the steady state (Newton fails on the conserved totals and leaves RoadRunner's conserved-moiety
    analysis on, which scrambles the amounts' order: switch it off and integrate) and the switches at a time of the condition (CVODE cannot step onto a jump at tight tolerances:
    stop just short of it and restart)."""
    problem = load_petab(isensee_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations.copy()
    ref["obs"] = ref["observableId"].str.split("__").str[0]               # the benchmark's own ids carry the datasets
    sims = sims.assign(obs=sims["observableId"])
    key = ["obs", "simulationConditionId", "time", "observableParameters"]
    for d in (sims, ref):
        d["observableParameters"] = d["observableParameters"].fillna("")
        d["_k"] = d.groupby(key).cumcount()
    both = sims.merge(ref[key + ["_k", "simulation"]], on=key + ["_k"], suffixes=("", "_ref"))
    assert len(sims) == len(ref) == len(both) == 687
    rel = (both["simulation"] - both["simulation_ref"]).abs() / both["simulation_ref"].abs().clip(lower=1e-12)
    assert rel.max() < 1e-8


def test_every_rate_equals_the_sbml_at_random_states(isensee_petab):
    """The 21 time derivatives of the generated model equal the SBML's at random amounts, random parameters and random inputs (so every rate and every factor is right);
    the three species left out are 0 in the SBML and stay 0, and PDE is the parameter that the SBML's species is."""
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
    problem = load_petab(isensee_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 21
    ref_ids = list(ref.model.getFloatingSpeciesIds())
    assert len(ref_ids) == 25
    name = lambda s: s[: -len("_Cyt")]                                                       # noqa: E731
    inputs = {"Fsk": "Fsk_level", "IBMXex": "IBMX_level", "H89": "H89_level", "Sp8_Br_cAMPS_AM": "Sp8_Br_cAMPS_AM_level",
              "Rp8_Br_cAMPS_pAB": "Rp8_Br_cAMPS_pAB_level", "Rp8_pCPT_cAMPS_pAB": "Rp8_pCPT_cAMPS_pAB_level", "Rp_cAMPS_pAB": "Rp_cAMPS_pAB_level"}
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds()) - set(inputs)
    for _ in range(3):
        for p in sorted(shared):
            v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5)) if mine[p] not in (0.0,) else 0.0
            ref[p] = v
            mine[p] = v
        for inp, level in inputs.items():
            v = float(rng.choice([0.0, rng.uniform(0.1, 20)]))
            mine[inp] = v
            ref[level] = v
            ref[level.replace("_level", "_time").replace("_pAB_time", "_pAB_incubation_time")] = 0.0        # on from the start
        for s in species:
            v = float(10 ** rng.uniform(-3, 1))
            mine[s] = v
            ref[name(s)] = v
        pde = float(10 ** rng.uniform(-1, 1))
        mine["PDE"] = pde
        ref["PDE"] = pde
        for s in DEAD_SPECIES:
            ref[s] = 0.0
        want = dict(zip(ref_ids, ref.getRatesOfChange()))
        got = dict(zip(species, mine.getRatesOfChange()))
        scale = max(abs(v) for v in want.values())
        for s in species:
            assert got[s] == pytest.approx(want[name(s)], rel=1e-9, abs=1e-12 * scale), s
        for s in DEAD_SPECIES + ("PDE",):
            assert want[s] == 0.0


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(isensee_petab):
    """Every observable equals PEtab's at the nominal parameters and at random ones (the dataset scales and the sigmas' parameters move too); the pre-equilibration block of 1e5
    minutes is the steady state to the precision of the comparison."""
    r = compare(isensee_petab, PROJECT, "Isensee", column_of=_column)
    assert r["n"] == 687
    assert r["max_abs"] < 1e-4
    assert r["max_rel"] < 1e-7
    assert abs(r["llh_pyantigen"] - r["llh_petab"]) < 1e-8 * abs(r["llh_petab"])
    problem = load_petab(isensee_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {}
    for k in table.index:
        if table.loc[k, "estimate"] != 1:
            continue
        lo, hi = float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])
        pars[k] = float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), lo, hi))
    r = compare(isensee_petab, PROJECT, "Isensee", pars, column_of=_column)
    assert r["max_abs"] < 1e-5 * max(1.0, float(r["table"]["simulation"].abs().max()))
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_objective_at_nominal_is_petabs_with_the_models_own_sigma(isensee_petab):
    """The sigma of each point is a rule of the model (a product of fitted parameters), so the objective is PEtab's full likelihood, ``compare_fits`` scores it as such, and the
    RoadRunner objective (no priors) equals the reference's NLL less the priors' term."""
    from compare_fits import score, signal_noise
    problem = load_petab(isensee_petab / "problem.yaml")
    assert signal_noise(problem)
    table = problem.parameters
    est = list(table.index[table["estimate"] == 1])
    nominal = nominal_values(problem)
    sc = score(problem, {k: nominal[k] for k in est})
    assert sc["noise_model"] == "signal"
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Isensee", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "123 block(s), 687 points, k=46 parameters + 0 estimated sigma(s) = 46" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"] - sc["prior_nll"], abs=0.01)           # the engine prints two decimals
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 687 * np.log(2 * np.pi) - prior_terms(problem)[1], abs=1e-6)


def test_the_estimated_parameters_the_bounds_and_the_priors_are_petabs(isensee_petab, project_modules):
    """46 parameters on log10 scales with PEtab's bounds; 20 normal priors on them (parameterScaleNormal, mean and sd in decades); the reference's term at the nominal point is the sum
    by hand."""
    problem = load_petab(isensee_petab / "problem.yaml")
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, PRIORS, OPTIMIZATION_Isensee_amici
    table = problem.parameters
    est = table[table["estimate"] == 1]
    assert set(BOUNDS) == set(est.index) and len(BOUNDS) == 46
    assert set(est["parameterScale"]) == {"log10"}
    assert set(OPTIMIZATION_Isensee_amici.parameter_scale.values()) == {"log10"}
    for k, (lo, hi) in BOUNDS.items():
        assert (float(est.loc[k, "lowerBound"]), float(est.loc[k, "upperBound"])) == pytest.approx((lo, hi))
    priors = est.dropna(subset=["objectivePriorType"])
    assert len(priors) == len(PRIORS) == 20 and set(priors["objectivePriorType"]) == {"parameterScaleNormal"}
    for item in PRIORS:
        first, second = (float(v) for v in priors.loc[item["param"], "objectivePriorParameters"].split(";"))
        assert math.log10(item["ref"]) == pytest.approx(first, rel=1e-12, abs=1e-12) and item["sigma"] == second
    nominal = nominal_values(problem)
    by_hand = sum(0.5 * ((math.log10(nominal[k]) - float(row["objectivePriorParameters"].split(";")[0])) / float(row["objectivePriorParameters"].split(";")[1])) ** 2
                  for k, row in priors.iterrows())
    assert prior_terms(problem)[0] == pytest.approx(by_hand, rel=1e-12)
    # the start point is the nominal one, clipped into the bounds (ki_IBMX and kf_Fsk sit at 1000, kdeg_cAMP at 1e-5: the bounds' edges)
    x0 = OPTIMIZATION_Isensee_amici.x0
    for k in BOUNDS:
        assert BOUNDS[k][0] <= x0[k] <= BOUNDS[k][1]
        assert x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]))


def test_the_data_the_sigmas_and_the_observables_are_petabs(isensee_petab):
    """Each of the 687 measurements is in the data file, in the column of its observable and dataset (replicates in further rows); the noise rules are PEtab's noiseFormulas
    with noiseParameter1 (the dataset's own scale) written out."""
    problem = load_petab(isensee_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert data.drop(columns=["condition", "time"]).notna().sum().sum() == len(problem.measurements) == 687
    m = problem.measurements.assign(col=problem.measurements.apply(_column, axis=1))
    for (cond, t, col), g in m.groupby(["simulationConditionId", "time", "col"]):
        got = data[(data["condition"] == cond) & (data["time"] == t)][col].dropna().to_numpy()
        assert sorted(got) == pytest.approx(sorted(g["measurement"]))
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text()
    assert "noise_pRII_Western := s_pRII_Western * rho_pRII_Western" in rules
    assert "noise_Calpha_Microscopy_JI09_160201_Drg453_452_CycNuc := s_Calpha_global * rho_Calpha_Microscopy" in rules
    for d in ("JI09_150302_Drg345_343_CycNuc", "JI09_150330_Drg350_348_CycNuc", "JI09_150330_Drg353_351_CycNuc", "JI09_151102_Drg421_418_Age"):
        assert f"noise_pRII_Microscopy_{d} := s_pRII_{d} * s_pRII_global * rho_pRII_Microscopy" in rules
        assert f"pRII_Microscopy_{d} := s_pRII_{d} * signal_pRII_Microscopy" in rules


def test_each_condition_is_a_pre_equilibration_and_events(isensee_petab, project_modules):
    """123 replicates; each switches on the inputs its condition has a level for, at T_PREEQUIL plus the condition's time; the ones that switch nothing on say so for AMICI."""
    problem = load_petab(isensee_petab / "problem.yaml")
    c = problem.conditions
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Experiment import EXPERIMENT_Isensee
    from Modules.Solver_settings import T_PREEQUIL
    reps = EXPERIMENT_Isensee.replicates
    assert len(reps) == 123
    quiet = [k for k, r in reps.items() if r.get("no_inputs")]
    pairs = {"Fsk": ("Fsk_level", "Fsk_time"), "IBMXex": ("IBMX_level", "IBMX_time"), "H89": ("H89_level", "H89_time"),
             "Sp8_Br_cAMPS_AM": ("Sp8_Br_cAMPS_AM_level", "Sp8_Br_cAMPS_AM_time"),
             "Rp8_Br_cAMPS_pAB": ("Rp8_Br_cAMPS_pAB_level", "Rp8_Br_cAMPS_pAB_incubation_time"),
             "Rp8_pCPT_cAMPS_pAB": ("Rp8_pCPT_cAMPS_pAB_level", "Rp8_pCPT_cAMPS_pAB_incubation_time"),
             "Rp_cAMPS_pAB": ("Rp_cAMPS_pAB_level", "Rp_cAMPS_pAB_incubation_time")}
    for k, rep in reps.items():
        want = {f"at (time >= {T_PREEQUIL + float(c.loc[k, t])!r}): {name} = {float(c.loc[k, lev])!r}" for name, (lev, t) in pairs.items() if c.loc[k, lev]}
        events = rep["Events"](rep, None)
        assert set(events.splitlines()) == want
        assert (k in quiet) == (not want)
    assert quiet and len(quiet) < 123
