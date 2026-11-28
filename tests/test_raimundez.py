"""Raimundez_PCB2020: the PyAntiGen project reproduces the PEtab problem (EGFR and MET signalling to ERK and AKT in two cell lines: 170 conditions that
each follow a pre-equilibration of the cell line and medium, 79 scaled observables, a declared sigma on every measurement, normal and Laplace priors)."""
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

from petab2pyantigen import emit
from petab2pyantigen.petab_reader import load_petab
from petab2pyantigen.reference import nominal_values, prior_terms, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "Raimundez_PCB2020"
MODEL = "Raimundez_PCB2020"


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def test_generated_model():
    """57 reactions (PEtab's 67 less the ten that need the MET inhibitor), 18 species in one compartment, 104 rules: the cell-line and medium rules, the
    two inputs, five signals and the 79 observables."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 57
    assert len(re.findall(r"^substanceOnly species \w+ in Cyt$", text, flags=re.M)) == 18
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 104
    assert sum(r.startswith(("pAKT_ID", "pMAPK_ID", "pEGFR_ID", "EGFR_ID", "MMET_ID")) for r in rules) == 79


def test_what_the_conversion_relies_on_in_the_conditions(raimundez_petab):
    """The MET inhibitor is 0 in all 174 conditions (so its four species and ten reactions, and KD_METinh and kdim_MMETinh, are not in the model),
    relative_ksyn_EGFR is 1, and every simulation condition differs from its pre-equilibration only in the two inputs."""
    problem = load_petab(raimundez_petab)
    c = problem.conditions
    assert set(c["METinh_level"]) == {0} and set(c["relative_ksyn_EGFR"]) == {1}
    m = problem.measurements[["preequilibrationConditionId", "simulationConditionId"]].drop_duplicates()
    assert len(m) == 170 and m["preequilibrationConditionId"].nunique() == 4
    other = [k for k in c.columns if k not in ("CET_level", "EGF_level", "conditionId", "conditionName")]
    for pre, sim in zip(m["preequilibrationConditionId"], m["simulationConditionId"]):
        assert (c.loc[pre, other] == c.loc[sim, other]).all()
        assert c.loc[pre, "CET_level"] == 0 and c.loc[pre, "EGF_level"] == 0          # the pre-equilibration has every input off


def test_petab_reference_matches_the_benchmarks_own_simulations(raimundez_petab):
    """All 627 rows agree to 5e-5. The pre-equilibration is a steady state (Newton fails on this model: species that only decay make its Jacobian
    singular, so the reference integrates until every rate is 1e-10 of its state); the benchmark's own simulation is ~1e-5 off it."""
    problem = load_petab(raimundez_petab)
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    both = sims.merge(problem.simulations[key + ["simulation"]], on=key, suffixes=("", "_ref"))
    assert len(sims) == len(both) == 627
    rel = (both["simulation"] - both["simulation_ref"]).abs() / both["simulation_ref"].abs().clip(lower=1e-12)
    assert rel.max() < 5e-5


def test_every_rate_equals_the_sbml_at_random_states(raimundez_petab):
    """The 18 time derivatives of the generated model equal the SBML's at random amounts, random parameters, random cell-line / medium flags and random
    input levels (so every rate, every xi factor and every rule is right); the four MET-inhibitor species are 0 in the SBML and stay 0."""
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
    problem = load_petab(raimundez_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 18
    ref_ids = list(ref.model.getFloatingSpeciesIds())
    name = lambda s: s[: -len("_Cyt")]                                                       # noqa: E731
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds()) - set(mine.getAssignmentRuleIds())
    for _ in range(3):
        for p in sorted(shared):
            v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5)) if mine[p] not in (0.0, 1.0) or p.startswith(("d_", "xi_")) else float(mine[p])
            ref[p] = v
            mine[p] = v
        flags = dict(HS746T=float(rng.integers(0, 2)), hunger_medium=float(rng.integers(0, 2)), EGF_level=float(rng.choice([0, 5, 100])),
                     CET_level=float(rng.choice([0, 1, 50])))
        flags["MKN1"] = 1.0 - flags["HS746T"]
        for k, v in flags.items():
            ref[k] = v
            mine[k] = v
        ref["METinh_level"] = 0.0
        # (the SBML's input rules carry piecewise(0, time < 0, 1): at t = 0 they are on)
        for s in species:
            v = float(10 ** rng.uniform(-3, 2))
            mine[s] = v
            ref[name(s)] = v
        for s in ref_ids:
            if name(s + "_Cyt") not in [name(x) for x in species]:
                ref[s] = 0.0
        want = dict(zip(ref_ids, ref.getRatesOfChange()))
        got = dict(zip(species, mine.getRatesOfChange()))
        scale = max(abs(v) for v in want.values())
        for s in species:
            assert got[s] == pytest.approx(want[name(s)], rel=1e-9, abs=1e-12 * scale), s
        for s in ref_ids:
            if s + "_Cyt" not in species:
                assert want[s] == 0.0


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(raimundez_petab):
    """Every observable equals PEtab's at the nominal parameters and at random ones (the 79 scales and the 15 linear deltas move too); the pre-equilibration
    block of 1e5 min is the steady state to the precision of the comparison."""
    r = compare(raimundez_petab, PROJECT, "Raimundez")
    assert r["n"] == 627
    assert r["max_abs"] < 1e-6
    assert abs(r["llh_pyantigen"] - r["llh_petab"]) < 1e-7 * abs(r["llh_petab"])
    problem = load_petab(raimundez_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    unused = ("KD_METinh", "kdim_MMETinh")
    pars = {}
    for k in table.index:
        if table.loc[k, "estimate"] != 1 or k in unused:
            continue
        lo, hi = float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])
        if table.loc[k, "parameterScale"] == "lin":
            pars[k] = float(np.clip(nominal[k] + rng.uniform(-0.3, 0.3), lo, hi))
        else:
            pars[k] = float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), lo, hi))
    r = compare(raimundez_petab, PROJECT, "Raimundez", pars)
    assert r["max_abs"] < 1e-5 * max(1.0, float(r["table"]["simulation"].abs().max()))
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(raimundez_petab):
    """No sigma is estimated: the NLL is 0.5 sum (r / sigma_i)^2 + sum ln sigma_i, PEtab's -log L less N/2 ln 2 pi. RoadRunner's objective has no priors: it
    equals the reference's NLL less the priors' term. 134 parameters (PEtab's 136, less the two of the MET inhibitor)."""
    from compare_fits import score
    problem = load_petab(raimundez_petab)
    sc = score(problem, nominal_values(problem))
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Raimundez", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "415 block(s), 627 points, k=134 parameters + 0 estimated sigma(s) = 134" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"] - sc["prior_nll"], abs=2e-3)
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 627 * np.log(2 * np.pi) - prior_terms(problem)[1], abs=1e-6)


def test_the_priors_are_petabs(raimundez_petab, project_modules):
    """17 normal priors on log10 parameters and 15 Laplace priors (location 0, scale 3) on linear ones, as the AMICI route's priors; the reference's
    term at the nominal point is the sum by hand."""
    problem = load_petab(raimundez_petab)
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, PRIORS
    table = problem.parameters
    est = table[(table["estimate"] == 1) & ~table.index.isin(["KD_METinh", "kdim_MMETinh"])]
    assert set(BOUNDS) == set(est.index) and len(BOUNDS) == 134
    for k, (lo, hi) in BOUNDS.items():
        assert (float(est.loc[k, "lowerBound"]), float(est.loc[k, "upperBound"])) == pytest.approx((lo, hi))
    priors = est.dropna(subset=["objectivePriorType"])
    assert len(priors) == len(PRIORS) == 32
    for item in PRIORS:
        row = priors.loc[item["param"]]
        first, second = (float(v) for v in row["objectivePriorParameters"].split(";"))
        if item.get("kind") == "laplace":
            assert row["objectivePriorType"] == "laplace" and row["parameterScale"] == "lin"
            assert (item["ref"], item["sigma"]) == (first, second)
        else:
            assert row["objectivePriorType"] == "parameterScaleNormal" and row["parameterScale"] == "log10"
            assert math.log10(item["ref"]) == pytest.approx(first, rel=1e-12) and item["sigma"] == second
    nominal = nominal_values(problem)
    by_hand = 0.0
    for k, row in priors.iterrows():
        first, second = (float(v) for v in row["objectivePriorParameters"].split(";"))
        if row["objectivePriorType"] == "laplace":
            by_hand += abs(nominal[k] - first) / second
        else:
            by_hand += 0.5 * ((math.log10(nominal[k]) - first) / second) ** 2
    assert prior_terms(problem)[0] == pytest.approx(by_hand, rel=1e-12)


def test_the_data_the_sigmas_and_the_observables_are_petabs(raimundez_petab):
    """The 79 observable rules are PEtab's 79 ids; each measurement and its sigma are in the data file; every row's observable parameter is s_<its observable>."""
    problem = load_petab(raimundez_petab)
    sys.path.insert(0, str(ROOT))
    from antimony_modules.Signaling.egfr_met_erk_akt_Raimundez_PCB2020 import observable_ids
    assert sorted(observable_ids()) == sorted(problem.observables.index.str.replace(r"^observable_", "", regex=True)) or \
        sorted(observable_ids()) == sorted(problem.observables.index)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    assert len(data) == len(problem.measurements) == 627
    for _, row in problem.measurements.iterrows():
        sub = data[(data["condition"] == row["simulationConditionId"]) & (data["time"] == row["time"]) & (data["observable"] == row["observableId"])]
        assert len(sub) == 1
        assert sub["measurement"].iloc[0] == pytest.approx(row["measurement"], rel=1e-9)
        assert sub["sigma"].iloc[0] == pytest.approx(row["noiseParameters"], rel=1e-9)
        assert row["observableParameters"] == f"s_{row['observableId']}"


def test_each_condition_is_a_pre_equilibration_and_an_event(raimundez_petab, project_modules):
    """170 replicates; the 22 that switch no input on have no event (and say so for AMICI), the others set the EGF and cetuximab levels at the end of the
    pre-equilibration; the cell line and medium are the condition's flags."""
    problem = load_petab(raimundez_petab)
    eff = emit.effective_condition_values(problem)
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Experiment import EXPERIMENT_Raimundez
    from Modules.Solver_settings import T_PREEQUIL
    reps = EXPERIMENT_Raimundez.replicates
    assert len(reps) == 170
    quiet = [k for k, r in reps.items() if r.get("no_inputs")]
    assert len(quiet) == 22
    for k, rep in reps.items():
        for col in ("CET_level", "EGF_level", "HS746T", "MKN1", "hunger_medium"):
            assert rep[col] == pytest.approx(float(eff.loc[k, col]))
        events = rep["Events"](rep, None)
        assert bool(events) == (k not in quiet)
        for line in events.splitlines():
            assert line.startswith(f"at (time >= {T_PREEQUIL!r}): ")
