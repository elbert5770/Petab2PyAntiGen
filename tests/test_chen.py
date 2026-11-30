"""Chen_MSB2009: the PyAntiGen project reproduces the PEtab problem (the ErbB network: 500 species and 827 reversible mass-action reactions in 107 groups of rate constants, four ligand
conditions, 120 phosphorylation measurements with a declared sigma, 155 estimated parameters)."""
import collections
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
from petab2pyantigen.reference import _ramp_windows, nominal_values, simulate_petab

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Chen_MSB2009"
MODEL = "Chen_MSB2009"


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def _module():
    sys.path.insert(0, str(ROOT))
    from antimony_modules.Signaling import erbb_network_Chen_MSB2009 as mod
    return mod


def test_generated_model():
    """827 reactions (the SBML's), 500 species in one compartment, 6 smoothed steps and 3 observables as rules."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^r\d+ : .*;", text, flags=re.M)) == 827
    assert len(re.findall(r"^substanceOnly species c\d+_Cyt in Cyt$", text, flags=re.M)) == 500
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert [r.split(" := ")[0] for r in rules] == ["Step10Mio", "Step33", "Step1", "StepMini", "Step5", "StepLate", "AKT_PP", "ERB_B1_P_tot", "ERK_PP"]


def test_the_reaction_table_is_the_sbmls_reactions(chen_petab):
    """Every one of the SBML's 827 reactions is, exactly once, a row of REACTION_GROUPS: the same reactants (a stoichiometry of 2 is a ``^2``), the same product, the same forward and backward
    constants; the law is ``cyt * (kf * reactants - kr * product)``, the product its only modifier, nothing else (no other term, no stoichiometry of a product other than 1)."""
    mod = _module()
    model = libsbml.readSBMLFromFile(str(chen_petab / "model.xml")).getModel()
    specs = {s.getId() for s in model.getListOfSpecies()}
    assert len(specs) == 500 and model.getCompartment("cyt").getSize() == 1.0
    sbml = collections.Counter()
    for r in model.getListOfReactions():
        law = libsbml.formulaToL3String(r.getKineticLaw().getMath())
        assert law.startswith("cyt * ") and r.getReversible()
        reac = sorted(x.getSpecies() + ("" if x.getStoichiometry() == 1 else "^2") for x in r.getListOfReactants())
        (prod,) = [x.getSpecies() for x in r.getListOfProducts()]
        assert [x.getStoichiometry() for x in r.getListOfProducts()] == [1.0]
        assert [x.getSpecies() for x in r.getListOfModifiers()] == [prod]
        body = law[len("cyt * "):]
        m = re.fullmatch(r"\((.*) - (.*)\)", body)
        if m:
            fwd, back = m.groups()
            ft = fwd.split(" * ")
            kf = "*".join(t for t in ft if t not in specs and not t.endswith("^2"))
            assert sorted(t for t in ft if t in specs or t.endswith("^2")) == reac, law
        else:
            m = re.fullmatch(r"-(\w+) \* (\w+)", body)
            back, kf = f"{m.group(1)} * {m.group(2)}", "0"
        bt = back.split(" * ")
        assert [t for t in bt if t in specs] == [prod], law
        (kr,) = [t for t in bt if t not in specs]
        sbml[(kf, kr, "+".join(reac), prod)] += 1
    table = collections.Counter()
    for kf, kr, rows in mod.reaction_groups():
        for reactants, product in rows:
            table[("0" if kf is None else kf, kr, "+".join(sorted(reactants.split("+"))), product)] += 1
    assert table == sbml and sum(table.values()) == 827
    assert len(mod.reaction_groups()) == 107


def test_what_the_conversion_relies_on_in_the_sbml(chen_petab):
    """No events; c1 (EGF), c514 (HRG) and the Step* are parameters / rules, not species; the six smoothed steps are quarter-sine ramps of 0.01 s at 1800 s (2660 s for StepLate) of the
    amplitude the module has; c515 and c285 are rules equal to 0 that nothing uses; 27 species start above 0 (concentrations); the conditions set c1 and c514 only; the observables are sums of
    species over the observable parameter; every noise value is a number."""
    mod = _module()
    problem = load_petab(chen_petab / "problem.yaml")
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    assert model.getNumEvents() == 0 and model.getNumInitialAssignments() == 0
    assert not {"c1", "c514", "c285", "c515"} & {s.getId() for s in model.getListOfSpecies()}
    rules = {model.getRule(i).getVariable(): libsbml.formulaToL3String(model.getRule(i).getMath()) for i in range(model.getNumRules())}
    assert rules["c515"] == rules["c285"] == "0"
    assert set(mod.STEPS) == {r for r in rules if r.startswith("Step") and r != "Step0"}
    for name, (amplitude, t_on) in mod.STEPS.items():
        mine = libsbml.formulaToL3String(libsbml.parseL3Formula(mod.smooth_step(amplitude, t_on)))
        if amplitude == 1:                                   # PEtab writes Step1 without the factor 1
            mine = mine.replace("1 * piecewise", "piecewise")
        assert mine == rules[name], name
    law_text = " ".join(libsbml.formulaToL3String(r.getKineticLaw().getMath()) for r in model.getListOfReactions())
    assert not re.search(r"\bc515\b|\bc285\b", law_text) and not re.search(r"\bc515\b|\bc285\b", " ".join(problem.observables["observableFormula"]))
    init = {s.getId(): s.getInitialConcentration() for s in model.getListOfSpecies() if s.getInitialConcentration() > 0}
    assert len(init) == 27 and all(s.getInitialAmount() == 0 for s in model.getListOfSpecies())
    ic = pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_InitialConditions.csv").set_index("Species")["InitialCondition"]
    assert {k.removesuffix("_Cyt"): v for k, v in ic.items()} == init
    assert set(problem.conditions.columns) - {"conditionId", "conditionName"} == {"c1", "c514"}
    assert problem.measurements["noiseParameters"].map(lambda v: isinstance(v, (int, float))).all() and problem.measurements["preequilibrationConditionId"].isna().all()
    assert set(problem.observables["observableTransformation"]) == {"lin"} and len(problem.measurements) == 120
    scale_of = {"AKT_PP": "AKT_t", "ERB_B1_P_tot": "EGFR_t", "ERK_PP": "ERK_t"}
    for name, formula in problem.observables["observableFormula"].items():
        assert mod.OBSERVABLES[name].replace(" ", "") == formula.replace("observableParameter1_" + name, scale_of[name]).replace(" ", ""), name
    assert set(problem.measurements["observableParameters"]) == set(scale_of.values())


def test_ramp_windows_are_found_in_the_sbml(chen_petab):
    """The reference crosses the ligand step in a window at a loose tolerance (a tight one never returns); the windows are those of the six Step rules."""
    model = libsbml.readSBMLFromFile(str(chen_petab / "model.xml")).getModel()
    assert _ramp_windows(model) == [(1799.99, 1800.0), (2659.99, 2660.0)]


def test_petab_reference_matches_the_benchmarks_own_simulations(chen_petab):
    """All 120 rows agree to 3e-3 relative: the benchmark's table is NOT what two solvers that agree with each other give (RoadRunner with the ramp window and AMICI with the breakpoints as events
    differ by 1e-7 from each other, and both by up to 2.8e-3 from the table)."""
    problem = load_petab(chen_petab / "problem.yaml")
    sims = simulate_petab(problem)
    ref = problem.simulations
    assert len(sims) == len(ref) == 120
    rel = (sims["simulation"].values - ref["simulation"].values) / np.maximum(np.abs(ref["simulation"].values), 1e-9)
    assert np.abs(rel).max() < 3e-3


def test_every_rate_equals_the_sbml_at_random_states(chen_petab):
    """All 500 time derivatives equal the SBML's at random amounts, random rate constants and times before, in and after the ligand step (827 rate laws, the steps included)."""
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
    problem = load_petab(chen_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    skip = set(ref.getAssignmentRuleIds()) | set(mine.getAssignmentRuleIds()) | {"V_Cyt"}
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - skip
    assert {"k2", "kd2", "k4b", "c1", "c514", "Step0"} <= shared and len(shared) == 188
    ids = [s for s in ref.model.getFloatingSpeciesIds()]
    assert len(ids) == 500
    worst = 0.0
    for time in (0.0, 1800.0 - 0.02, 1799.995, 2000.0, 2700.0):
        for p in sorted(shared):
            v = float(10 ** rng.uniform(-6, 1))
            if p in ("c1", "c514"):
                v = float(10 ** rng.uniform(-11, -8))
            if p == "Step0":
                v = 0.0
            ref[p] = v
            mine[p] = v
        for s in ids:
            v = float(10 ** rng.uniform(0, 6))
            ref[s] = v
            mine[f"{s}_Cyt"] = v
        ref.model.setTime(time)
        mine.model.setTime(time)
        want = np.array(ref.getRatesOfChange(), dtype=float)
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        have = np.array([got[f"{s}_Cyt"] for s in ref.model.getFloatingSpeciesIds()], dtype=float)
        scale = np.maximum(np.abs(want), 1e-300)
        worst = max(worst, float(np.max(np.abs(have - want) / np.maximum(scale, 1e-12 * np.abs(want).max()))))
    assert worst < 1e-9


def test_the_data_are_petabs_measurements_with_their_sigmas(chen_petab):
    """Four conditions of ten times; a column per observable and its sigma beside it (120 numbers)."""
    problem = load_petab(chen_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 40
    for row in problem.measurements.itertuples():
        line = data[(data["condition"] == row.simulationConditionId) & (data["time"] == row.time)].iloc[0]
        assert line[row.observableId] == row.measurement and line[f"sigma_{row.observableId}"] == float(row.noiseParameters)
    cond = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    for cid, row in problem.conditions.iterrows():
        assert cond.loc[cid, "c1"] == row["c1"] and cond.loc[cid, "c514"] == row["c514"]


def test_the_fitted_parameters_are_petabs_estimated_ones(chen_petab, project_modules):
    """The 155 parameters PEtab estimates, on a log10 scale, with PEtab's bounds (computed from the nominal values: 1e-5 or a tenth of it, up to 1000); 33 rate constants fixed at 0; the start is
    the nominal point."""
    problem = load_petab(chen_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Chen, OPTIMIZATION_Chen_amici, OPTIMIZATION_Chen_lm
    estimated = set(table.index[table["estimate"] == 1])
    assert set(BOUNDS) == estimated and len(BOUNDS) == 155
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table.loc[sorted(estimated), "parameterScale"]) == {"log10"} and OPTIMIZATION_Chen.parameter_scale == "log10"
    assert int(((table["estimate"] == 0) & (table["parameterScale"] == "lin") & (table["nominalValue"] == 0)).sum()) == 33
    assert OPTIMIZATION_Chen_lm.method == "LM" and OPTIMIZATION_Chen_amici.method == "L-BFGS-B"
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Chen.x0[k] == pytest.approx(nominal[k], rel=1e-12)


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(chen_petab):
    """Needs AMICI (WSL / Linux; the engine cannot cross the ligand step on RoadRunner): 12 blocks (four conditions, three observables), 120 points, 155 parameters, no sigma estimated; the
    engine's NLL is the reference's score."""
    pytest.importorskip("amici")
    from compare_fits import score
    problem = load_petab(chen_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 0
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "ChenAMICI", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "12 block(s), 120 points, k=155 parameters + 0 estimated sigma(s) = 155" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], rel=1e-5)
