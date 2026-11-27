"""SalazarCavazos_MBoC2020: the PyAntiGen project reproduces the PEtab problem (EGFR dimerization, multisite phosphorylation and adaptor
binding; 618 reactions among 75 anonymous species that are 18 modification states in four forms, written as eight loops; a declared
sigma on every measurement)."""
import collections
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
from petab2pyantigen.reference import nominal_values, simulate_petab
from petab2pyantigen.verify import compare

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "problems" / "SalazarCavazos_MBoC2020"
MODEL = "SalazarCavazos_MBoC2020"
ANCHORS = {"species_1": "EGF_C1", "species_2": "EGFR_Free_uuu_C1", "species_3": "GRB2_C1", "species_4": "SHC1_C1"}


def _generate():
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)


def _reactions(model):
    """(id, sorted reactants, sorted products, the rate law's parameters) of every reaction of a libsbml model."""
    import libsbml
    species = {s.getId() for s in model.getListOfSpecies()}
    out = []
    for r in model.getListOfReactions():
        tokens = re.findall(r"[A-Za-z_][A-Za-z_0-9]*", libsbml.formulaToL3String(r.getKineticLaw().getMath()))
        params = frozenset(t for t in tokens if t not in species and t not in ("V_C1", "C1"))
        out.append((r.getId(), tuple(sorted(x.getSpecies() for x in r.getListOfReactants())),
                    tuple(sorted(x.getSpecies() for x in r.getListOfProducts())), params))
    return out


def _isomorphism(rp, ro):
    """PEtab species -> ours, by colour refinement on the union of the two reaction graphs, from four anchors (EGF, free EGFR, GRB2, SHC1).

    A species' colour is refined by the colours of the reactions it is in (their rate parameters and their other participants), until the
    partition stops changing. The network has no symmetry (donor and receiver differ in rate, the three tyrosines and the two adaptors in
    parameters), so every class ends up with one species from each model."""
    nodes = {}
    for side, rx in (("p", rp), ("o", ro)):
        for _rid, re_, pr_, _params in rx:
            for sp in re_ + pr_:
                nodes.setdefault((side, sp), "S")
    for a, b in ANCHORS.items():
        nodes[("p", a)] = nodes[("o", b)] = f"anchor:{b}"
    rcol = {(side, rid): ("R", tuple(sorted(params))) for side, rx in (("p", rp), ("o", ro)) for rid, _r, _p, params in rx}
    for step in range(60):
        new_r = {(side, rid): hash((rcol[(side, rid)], tuple(sorted(nodes[(side, x)] for x in re_)), tuple(sorted(nodes[(side, x)] for x in pr_))))
                 for side, rx in (("p", rp), ("o", ro)) for rid, re_, pr_, _params in rx}
        acc = collections.defaultdict(list)
        for side, rx in (("p", rp), ("o", ro)):
            for rid, re_, pr_, _params in rx:
                for x in re_:
                    acc[(side, x)].append((new_r[(side, rid)], "r"))
                for x in pr_:
                    acc[(side, x)].append((new_r[(side, rid)], "p"))
        new_n = {k: hash((nodes[k], tuple(sorted(acc[k])))) for k in nodes}
        stable = len(set(new_n.values())) == len(set(nodes.values())) and step > 2
        nodes, rcol = new_n, new_r
        if stable:
            break
    classes = collections.defaultdict(lambda: {"p": [], "o": []})
    for (side, x), c in nodes.items():
        classes[c][side].append(x)
    return {d["p"][0]: d["o"][0] for d in classes.values() if len(d["p"]) == 1 and len(d["o"]) == 1}


def test_generated_model():
    """618 reactions (PEtab's, none merged), 75 species in one compartment, 7 rules; eight loops write them."""
    _generate()
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    assert len(re.findall(r"^\w+ : .*;", text, flags=re.M)) == 618
    assert len(re.findall(r"^substanceOnly species \w+ in C1$", text, flags=re.M)) == 75
    assert len(re.findall(r"^substanceOnly species EGFR_\w+ in C1$", text, flags=re.M)) == 72
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 7
    names = re.findall(r"^(\w+) : ", text, flags=re.M)
    counts = collections.Counter(n.split("_")[0] for n in names)
    assert counts["Dimerization"] == 324 and counts["EGF"] == 36 and counts["Dimer"] == 36


def test_petab_reference_matches_the_benchmarks_own_simulations(salazar_petab):
    """All 18 rows agree; the time course needs the observables' rule variables (sums of species) read at every time, not once at the end."""
    problem = load_petab(salazar_petab)
    sims = simulate_petab(problem)
    key = ["observableId", "simulationConditionId", "time"]
    both = sims.merge(problem.simulations[key + ["simulation"]], on=key, suffixes=("", "_ref"))
    assert len(both) == len(sims) == 18
    assert ((both["simulation"] - both["simulation_ref"]).abs() / both["simulation_ref"].abs()).max() < 1e-6
    t = both[both["simulationConditionId"] == "EGF25nM"].groupby("observableId")["simulation"].nunique()
    assert (t == 3).all()                           # the three times differ


def test_the_generated_network_is_petabs_with_its_species_named(salazar_petab):
    """PEtab's species are ``species_1`` ... ``species_75``. Matching the two reaction graphs from four anchors maps all 75 one to one, and each of
    PEtab's 618 reactions then has exactly one image with the same rate-law parameters: the eight loops write PEtab's network, nothing more or less."""
    import libsbml
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        sbml = te.antimonyToSBML(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    doc_o = libsbml.readSBMLFromString(sbml)
    doc_p = libsbml.readSBMLFromFile(str(load_petab(salazar_petab).sbml_path))
    rp, ro = _reactions(doc_p.getModel()), _reactions(doc_o.getModel())
    mapping = _isomorphism(rp, ro)
    assert len(mapping) == 75 and set(mapping.values()) == {s.getId() for s in doc_o.getModel().getListOfSpecies()}
    ours = collections.Counter((r[1], r[2], r[3]) for r in ro)
    for _rid, re_, pr_, params in rp:
        assert ours[(tuple(sorted(mapping[a] for a in re_)), tuple(sorted(mapping[a] for a in pr_)), params)] == 1
    assert mapping["species_5"] == "EGFR_Bound_uuu_C1" and mapping["species_6"] == "EGFR_Donor_uuu_C1" and mapping["species_7"] == "EGFR_Receiver_uuu_C1"


def test_every_rate_equals_the_sbml_at_random_states(salazar_petab):
    """The 75 time derivatives of the generated model equal the SBML's at random amounts and random parameters (so each rate constant and each
    factor of every reaction is right, not only the graph)."""
    import libsbml
    import roadrunner
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        _generate()
        text = load_antimony_files(MODEL, str(ROOT))
        mine = te.loada(text)
        sbml = te.antimonyToSBML(text)
    finally:
        os.chdir(cwd)
    problem = load_petab(salazar_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    doc_o = libsbml.readSBMLFromString(sbml)
    doc_p = libsbml.readSBMLFromFile(str(problem.sbml_path))
    mapping = _isomorphism(_reactions(doc_p.getModel()), _reactions(doc_o.getModel()))
    rng = np.random.default_rng(0)
    species = list(mine.model.getFloatingSpeciesIds())
    ref_ids = list(ref.model.getFloatingSpeciesIds())
    inverse = {v: k for k, v in mapping.items()}
    shared = (set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())) - set(ref.getAssignmentRuleIds())
    for _ in range(3):
        for p in sorted(shared):
            v = float(mine[p] * 10 ** rng.uniform(-0.5, 0.5))
            ref[p] = v
            mine[p] = v
        for s in species:
            v = float(10 ** rng.uniform(0, 5))
            mine[s] = v
            ref[inverse[s]] = v
        want = dict(zip(ref_ids, ref.getRatesOfChange()))
        got = dict(zip(species, mine.getRatesOfChange()))
        scale = max(abs(v) for v in want.values())
        for s in species:
            assert got[s] == pytest.approx(want[inverse[s]], rel=1e-9, abs=1e-12 * scale), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(salazar_petab):
    """The three percentages equal PEtab's at nominal and at random parameters; a random set moves the GRB2 and SHC1 totals, which are initial
    amounts (set by a hook for RoadRunner)."""
    r = compare(salazar_petab, PROJECT, "Salazar")
    assert r["n"] == 18
    assert r["max_rel"] < 1e-7
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-8)
    problem = load_petab(salazar_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.5, 0.5), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(salazar_petab, PROJECT, "Salazar", pars)
    assert r["max_rel"] < 1e-7
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-7 * abs(r["llh_petab"])


def test_objective_at_nominal_is_petabs_with_a_declared_sigma_on_every_point(salazar_petab):
    """No sigma is estimated: the NLL is 0.5 sum (r / sigma_i)^2 + sum ln sigma_i, PEtab's -log L less N/2 ln 2 pi, 6 parameters."""
    from compare_fits import score
    problem = load_petab(salazar_petab)
    sc = score(problem, nominal_values(problem))
    assert sc["neg_log_l"] == pytest.approx(367.18761, abs=1e-4)
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Salazar", "--no-fit"], cwd=PROJECT,
                          capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "12 block(s), 18 points, k=6 parameters + 0 estimated sigma(s) = 6" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"], abs=2e-3)          # the engine prints 3 decimals
    assert sc["nll"] == pytest.approx(sc["neg_log_l"] - 0.5 * 18 * np.log(2 * np.pi), abs=1e-6)


def test_the_data_and_the_sigmas_are_petabs(salazar_petab):
    problem = load_petab(salazar_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    for _, row in problem.measurements.iterrows():
        sub = data[(data["condition"] == row["simulationConditionId"]) & (data["time"] == row["time"])]
        assert len(sub) == 1
        assert sub[row["observableId"]].iloc[0] == pytest.approx(row["measurement"], rel=1e-12)
        assert sub[f"sigma_{row['observableId']}"].iloc[0] == pytest.approx(row["noiseParameters"], rel=1e-12)
    assert int(data[[c for c in data.columns if c.startswith("observable_")]].notna().sum().sum()) == 18


def test_the_condition_table_is_the_egf_each_experiment_has(salazar_petab):
    problem = load_petab(salazar_petab)
    eff = emit.effective_condition_values(problem)
    table = pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv").set_index("condition")
    assert len(table) == 4 and table["EGFconc"].to_dict() == pytest.approx(eff["EGFconc"].to_dict(), rel=1e-12)
