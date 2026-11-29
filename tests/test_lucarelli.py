"""Lucarelli_CellSystems2018: the PyAntiGen project reproduces the PEtab problem (TGF-beta / SMAD signalling to twelve genes in hepatocytes; 16 conditions, 65
observables, 1,755 measurements, 84 estimated parameters of which 12 are the genes' noise)."""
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
PROJECT = ROOT / "problems" / "Lucarelli_CellSystems2018"
MODEL = "Lucarelli_CellSystems2018"
DEAD_RATES = ("khomo2", "khomo3", "khomo4", "k_223", "k_224", "k_334", "k_344", "k_on_u", "kdiss_SS")
DEAD_SPECIES = ("ppS2_ppS2_ppS2", "ppS3_ppS3_ppS3", "S4_S4_S4", "ppS2_ppS2_ppS3", "ppS2_ppS2_S4", "ppS3_ppS3_S4", "ppS3_S4_S4", "S2_S4_S4")


def test_generated_model():
    """40 reactions (2 receptor, 6 SMAD monomer, 3 complexes with 5 dephosphorylations, 24 genes), 25 species in one compartment, 65 rules (one per observable)."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 40
    assert len(re.findall(r"^substanceOnly species \w+ in Cell$", text, flags=re.M)) == 25
    assert len((ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()) == 65
    assert "ppS2_ppS3_ppS3_dephosphorylation_of_ppS3 : ppS2_ppS3_ppS3_Cell -> pS3_Cell + ppS2_Cell + ppS3_Cell; V_Cell * 2 * S_dephosphos * (ppS2_ppS3_ppS3_Cell/V_Cell)" in text


def test_what_the_conversion_relies_on(lucarelli_petab):
    """The nine rate constants that would form or dissolve eight of the SBML's eleven trimers are fixed at 0 by PEtab, and those eight species are zero in
    every condition at every parameter vector (the SBML, simulated here by RoadRunner): they and their reactions are left out."""
    import roadrunner
    problem = load_petab(lucarelli_petab)
    table = problem.parameters
    assert (table.loc[list(DEAD_RATES), "estimate"] == 0).all() and (table.loc[list(DEAD_RATES), "nominalValue"] == 0).all()
    r = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    for p, v in nominal_values(problem).items():
        if p in r.model.getGlobalParameterIds() and p not in DEAD_RATES:
            r[p] = float(v * 10 ** rng.uniform(-0.3, 0.3))
    for name in DEAD_RATES:
        assert r[name] == 0.0
    for init_s2, init_tgfb in ((142.34, 1.0), (284.68, 0.1)):
        r.reset()
        r["init_S2"], r["init_S3"], r["init_S4"], r["init_TGFb"] = init_s2, 14.2, 208.4, init_tgfb
        sim = r.simulate(0, 600, 60, ["time"] + [f"[{s}]" for s in DEAD_SPECIES])
        assert np.abs(sim[:, 1:]).max() == 0.0


def test_petab_reference_matches_the_benchmarks_own_simulations(lucarelli_petab):
    """The 653 distinct (observable, condition, time) points of simulations.tsv (this file's order differs from the measurements')."""
    problem = load_petab(lucarelli_petab)
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    ref = problem.simulations.rename(columns={"simulationCondition": "simulationConditionId"})
    both = sims[key + ["simulation"]].drop_duplicates(key).merge(ref[key + ["simulation"]].drop_duplicates(key), on=key, suffixes=("", "_ref"))
    assert len(sims) == 1755 and len(both) == 653
    assert (np.abs(both["simulation"] - both["simulation_ref"]) / np.maximum(np.abs(both["simulation_ref"]), 1e-6)).max() < 1e-5


def test_every_rate_equals_the_sbml_at_random_states(lucarelli_petab):
    """The 25 time derivatives of the generated model equal the SBML's at random concentrations (the SBML's species are concentrations in a compartment of
    13.17, ours amounts) and random parameters, with the eight unpopulated trimers at 0."""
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
    problem = load_petab(lucarelli_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    assert len(species) == 25
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    V = ref["cell"]
    for _ in range(3):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.3, 0.3))
                ref[p] = v
                mine[p] = v
        for dead in DEAD_SPECIES:
            ref[f"[{dead}]"] = 0.0
        for s in species:
            sid = s.removesuffix("_Cell")
            conc = float(10 ** rng.uniform(-1, 1.5))
            ref[f"[{sid}]"] = conc
            mine[s] = conc * V
        for s in species:
            sid = s.removesuffix("_Cell")
            assert mine.getRatesOfChange()[species.index(s)] == pytest.approx(ref[f"{sid}'"], rel=1e-9, abs=1e-12), s


def test_each_observable_rule_equals_petabs_formula(lucarelli_petab):
    """All 65 rules (the immunoprecipitation ones are generated from the subunits of each species) equal PEtab's formula at random concentrations, with the
    eight unpopulated trimers at 0."""
    from antimony_modules.Signaling import tgfb_smad_Lucarelli_CellSystems2018 as M
    problem = load_petab(lucarelli_petab)
    obs = problem.observables
    assert tuple(obs.index) == M.OBSERVABLE_IDS
    rng = np.random.default_rng(3)
    V = 13.17
    live = ["TGFb", "Rec", "TGFb_pRec", *M.SMAD_SPECIES, *(f"gene{g}" for g in M.GENES)]
    names = live + list(DEAD_SPECIES)
    odd = 0
    for _ in range(3):
        conc = {s: (float(rng.uniform(0.5, 5)) if s in live else 0.0) for s in names}
        ns = {f"{s}_Cell": conc[s] * V for s in names}
        ns["V_Cell"], ns["gene_offset"] = V, 1e-6
        ns["log10"] = np.log10
        for oid in M.OBSERVABLE_IDS:
            if oid.endswith("_gene_expression_OE_nExpID100"):
                rule = f"log10({M.conc('gene' + M.GENE_OF[oid.split('_')[0]])} + gene_offset)"
            elif oid.startswith("TGFbR_"):
                rule = f"{M.conc('Rec')} + {M.conc('TGFb_pRec')}"
            else:
                rule = M.immunoprecipitation(oid)
            want = eval(str(obs.loc[oid, "observableFormula"]).replace("^", "**"), {"log10": np.log10}, dict(conc))
            if str(obs.loc[oid, "observableTransformation"]) == "log10":
                want = float(np.log10(want))
            got = float(eval(rule, {}, ns))
            assert got == pytest.approx(want, rel=1e-12, abs=1e-12), oid
            odd += "complexes_all" in oid and oid.startswith("S23IP_t")
    assert odd == 3 * 3                                    # the three combined S2/S3 precipitations with PEtab's weight of 4 are among them


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(lucarelli_petab):
    """All 1,755 observables equal PEtab's at the nominal parameters and at random ones (the conditions that start SMAD at the fitted totals move too)."""
    r = compare(lucarelli_petab, PROJECT, "Lucarelli")
    assert r["n"] == 1755 and r["max_abs"] < 1e-6
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(lucarelli_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1 and not k.startswith("sd_")}
    r = compare(lucarelli_petab, PROJECT, "Lucarelli", pars)
    assert r["max_abs"] < 1e-6
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_data_and_the_conditions_are_petabs(lucarelli_petab):
    problem = load_petab(lucarelli_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements
    assert len(data) == len(meas) == 1755
    gene = data["observable"].str.endswith("_gene_expression_OE_nExpID100")
    data.loc[gene, "measurement"] = 10 ** data.loc[gene, "measurement"]                         # genes are stored as log10
    key = ["simulationConditionId", "observableId", "time"]
    a = data.rename(columns={"condition": "simulationConditionId", "observable": "observableId"}).sort_values(key + ["measurement"])
    b = meas.sort_values(key + ["measurement"])
    np.testing.assert_allclose(a["measurement"].to_numpy(), b["measurement"].to_numpy(), rtol=1e-9)
    assert (a[key].to_numpy() == b[key].to_numpy()).all()
    mine = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    theirs = problem.conditions
    assert list(mine.index) == list(theirs.index) and len(mine) == 16
    for cond in theirs.index:
        assert mine.loc[cond, "init_TGFb"] == float(theirs.loc[cond, "init_TGFb"])
        for n in "234":
            v = str(theirs.loc[cond, f"init_S{n}"])
            assert mine.loc[cond, f"S{n}_from_total"] == int(v == f"S{n}tot")
            if v != f"S{n}tot":
                assert mine.loc[cond, f"init_S{n}"] == pytest.approx(float(v))


def test_the_fitted_parameters_are_petabs_estimated_ones(lucarelli_petab, project_modules):
    """72 parameters, all log10, with PEtab's bounds; the 12 noise parameters of the genes are profiled out."""
    problem = load_petab(lucarelli_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Lucarelli
    estimated = {k for k in table.index[table["estimate"] == 1] if not k.startswith("sd_")}
    assert set(BOUNDS) == estimated and len(BOUNDS) == 72
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    assert all(OPTIMIZATION_Lucarelli.x0[k] == pytest.approx(nominal[k], rel=1e-12) for k in BOUNDS)


def test_objective_at_nominal_is_petabs(lucarelli_petab):
    """65 blocks (one per observable: 53 declared sigmas, 12 profiled ones shared across the conditions), 1,755 points, 72 + 12 parameters as PEtab; the
    engine's NLL is the reference's score."""
    from compare_fits import score
    problem = load_petab(lucarelli_petab)
    sc = score(problem, nominal_values(problem))
    assert sc["n_estimated"] == 12 and sc["sigma_at_bound"] == []
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Lucarelli", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "65 block(s), 1755 points, k=72 parameters + 12 estimated sigma(s) = 84" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], rel=1e-5)                                     # the engine prints six digits
