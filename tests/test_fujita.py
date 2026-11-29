"""Fujita_SciSignal2010: the PyAntiGen project reproduces the PEtab problem (EGF to EGFR, Akt and S6 in PC12 cells: 9 species, 11 reactions; six EGF steps measured at 8 times in
three observables, 144 measurements with a declared sigma each, 19 estimated parameters)."""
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
from petab2pyantigen.reference import nominal_values
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Fujita_SciSignal2010"
MODEL = "Fujita_SciSignal2010"
STEPS = ["condition_step_00_1", "condition_step_00_3", "condition_step_01_0", "condition_step_03_0", "condition_step_10_0", "condition_step_30_0"]


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """11 reactions (the SBML's), 9 species in one compartment, 3 rules (PEtab's observables)."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 11
    assert len(re.findall(r"^substanceOnly species \w+ in Cell$", text, flags=re.M)) == 9
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert rules == ["pAkt_tot := scaling_pAkt_tot * (pAkt_Cell + pAkt_S6_Cell)", "pEGFR_tot := scaling_pEGFR_tot * (pEGFR_Cell + pEGFR_Akt_Cell)",
                     "pS6_tot := scaling_pS6_tot * pS6_Cell"]
    assert len(re.findall(r"EGFR_basal \* EGFR_turnover", text)) == 1


def test_what_the_conversion_relies_on_in_the_conditions_and_the_sbml(fujita_petab):
    """Only the six EGF steps have measurements; each holds EGF_0 (EGF_rate = 0) to EGF_end = 3600 s, the last measurement time, so EGF is the constant EGF_0 and the rule's switch
    off never acts. The pulses (EGF_end = 60) and ramps have no data. The SBML's synthesis rate has the number 68190 (the parameter EGFR_basal). Cell has volume 1."""
    problem = load_petab(fujita_petab / "problem.yaml")
    c, m = problem.conditions, problem.measurements
    assert list(dict.fromkeys(m["simulationConditionId"])) == STEPS
    assert len(c) == 16 and (c.loc[STEPS, "EGF_rate"] == 0).all() and (c.loc[STEPS, "EGF_end"] == 3600).all() and m["time"].max() == 3600
    assert set(c.loc[[k for k in c.index if "pulse" in k], "EGF_end"]) == {60}
    model = libsbml.readSBMLFromFile(str(problem.sbml_path)).getModel()
    law = libsbml.formulaToL3String(model.getReaction("v11_reaction_11").getKineticLaw().getMath())
    assert "68190" in law
    assert model.getCompartment("Cell").getSize() == 1.0
    out = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv")
    assert list(out["condition"]) == STEPS and list(out["EGF"]) == list(c.loc[STEPS, "EGF_0"])


def test_every_rate_equals_the_sbml_at_random_states(fujita_petab):
    """The nine time derivatives equal the SBML's at random amounts, random parameters and a random EGF (the SBML's rule is EGF_0 at t = 0 with EGF_rate = 0)."""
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
    problem = load_petab(fujita_petab / "problem.yaml")
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 9
    shared = ((set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds()))
    assert {"reaction_1_k1", "EGFR_turnover", "init_EGFR"} <= shared
    for _ in range(3):
        for p in sorted(shared):
            if p.startswith("V_"):
                continue
            v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5))
            ref[p] = v
            mine[p] = v
        egf = float(rng.choice([0.1, 1.0, 30.0]))
        ref["EGF_0"], ref["EGF_rate"], ref["EGF_end"] = egf, 0.0, 3600.0
        mine["EGF"] = egf
        for s in species:
            v = float(10 ** rng.uniform(-2, 6))
            sid = s.removesuffix("_Cell")
            ref[sid] = v
            mine[s] = v
        got = dict(zip(species, mine.getRatesOfChange()))
        for s in species:
            sid = s.removesuffix("_Cell")
            assert got[s] == pytest.approx(ref[f"{sid}'"], rel=1e-9, abs=1e-9), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(fujita_petab):
    """All three observables equal PEtab's at the nominal parameters and at random ones (the scales and the initial amounts move too). The reference switches EGF off just after
    3600 s (``time <= EGF_end``) and its integrator steps over that jump: pS6 at 3600 s differs by 2e-6 in the highest steps, which is the tolerance here."""
    r = compare(fujita_petab, PROJECT, "Fujita")
    assert r["n"] == 144
    assert r["max_abs"] < 5e-6 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-5)
    problem = load_petab(fujita_petab / "problem.yaml")
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(fujita_petab, PROJECT, "Fujita", pars)
    assert r["max_abs"] < 5e-6 * float(r["table"]["simulation"].abs().max())
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-4)


def test_the_data_and_their_sigmas_are_petabs(fujita_petab):
    """144 measurements in 48 rows, each with its declared sigma beside it."""
    problem = load_petab(fujita_petab / "problem.yaml")
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == 48 and data.drop(columns=["condition", "time"]).notna().all().all()
    for _, row in problem.measurements.iterrows():
        d = data[(data["condition"] == row["simulationConditionId"]) & (data["time"] == row["time"])]
        assert len(d) == 1
        assert d[row["observableId"]].iloc[0] == pytest.approx(row["measurement"], rel=1e-9, abs=1e-12)
        assert d["sigma_" + row["observableId"]].iloc[0] == pytest.approx(float(row["noiseParameters"]))
        assert row["observableParameters"] == f"scaling_{row['observableId']}"


def test_the_fitted_parameters_are_petabs_estimated_ones(fujita_petab, project_modules):
    """The 19 parameters PEtab estimates, all log10 with its bounds (1e-8 .. 1e8), started at the nominal values."""
    problem = load_petab(fujita_petab / "problem.yaml")
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Fujita, OPTIMIZATION_Fujita_lm
    assert set(BOUNDS) == set(table.index[table["estimate"] == 1]) and len(BOUNDS) == 19
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    assert set(table["parameterScale"]) == {"log10"} and OPTIMIZATION_Fujita.parameter_scale == "log10"
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Fujita.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)
    assert OPTIMIZATION_Fujita_lm.method == "LM"          # every sigma is declared: least squares is a route


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(fujita_petab):
    """No sigma is estimated: 18 blocks (six steps, three observables) of declared sigmas, 144 points, 19 parameters; the engine's NLL is the reference's score."""
    from compare_fits import score
    problem = load_petab(fujita_petab / "problem.yaml")
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 0
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Fujita", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "18 block(s), 144 points, k=19 parameters + 0 estimated sigma(s) = 19" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)
