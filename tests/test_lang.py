"""Lang_PLOSComputBiol2024: the PyAntiGen project reproduces the PEtab problem (a cell-cycle network of 124 species and 669 mass-action reactions in a cytoplasm and a nucleus
joined by the nuclear pore; one condition, 16 observables at 600 times, 294 estimated parameters of which 17 are the noise and 97 initial amounts)."""
import collections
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
PROJECT = ROOT / "problems" / "Lang_PLOSComputBiol2024"
MODEL = "Lang_PLOSComputBiol2024"
ZERO_RATE = "_rateLaw1"


class _Collector:
    """Stands in for the PyAntiGen model: collects what the module adds."""

    def __init__(self):
        self.reactions, self.rules = [], []

    def add_reaction(self, name, reactants, products, kind, rate):
        self.reactions.append((name, reactants, products, rate))

    def add_rule(self, text):
        self.rules.append(text)


def _module():
    from antimony_modules.CellCycle import cell_cycle_Lang_PLOSComputBiol2024 as module
    return module


def _expanded(module):
    c = _Collector()
    module.CellCycle_Lang_PLOSComputBiol2024.build(c)
    return c.reactions


def _sbml_id(module, species_id):
    alias, comp = species_id.rsplit("_", 1)
    return f"_{comp}__{module.SPECIES[alias][0]}"


def _terms(module, side):
    out = []
    for t in side:
        m = re.match(r"(\d+) (.*)", t)
        n, s = (int(m.group(1)), m.group(2)) if m else (1, t)
        out += [_sbml_id(module, s)] * n
    return tuple(sorted(out))


def test_generated_model():
    """663 reactions with 663 different names (a clash between two families once silently dropped 71 of them), 124 species in three compartments, a rule and a noise
    rule for each of the 16 observables."""
    subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
    text = (ROOT / "antimony_models" / MODEL / f"{MODEL}_reactions.txt").read_text()
    names = re.findall(r"^(\w+) : .*;", text, flags=re.M)
    assert len(names) == len(set(names)) == 663
    assert len(re.findall(r"^substanceOnly species \w+ in (Cyt|Nuc|Num)$", text, flags=re.M)) == 124
    assert re.findall(r"^compartment (\w+) := V_\w+$", text, flags=re.M) == ["Cyt", "Nuc", "Num"]
    rules = (ROOT / "antimony_models" / MODEL / f"{MODEL}_rules.txt").read_text().splitlines()
    assert len(rules) == 32 and rules[0].startswith("obs_cycA__nuc_median := oCCNA + sCCNA * (")
    assert rules[1] == "noise_obs_cycA__nuc_median := noiseParameter1 + noiseParameter2_cycA_nuc * obs_cycA__nuc_median"
    assert len(_expanded(_module())) == 663 and len({r[0] for r in _expanded(_module())}) == 663


def test_the_reactions_are_the_sbmls(lang_petab):
    """The module's reactions, each as (rate constant, reactants, products) in the SBML's species names, are the SBML's 669 minus the six that carry a rate constant
    of 0 that PEtab does not mention (Skp2 degrading p27): the same multiset, so the 234 mirrored rules, the 71 nuclear ones, the translations and the pore
    transport lose or gain nothing."""
    module = _module()
    mine = collections.Counter()
    for name, reactants, products, rate in _expanded(module):
        mine[(rate.split(" * ")[0], _terms(module, reactants), _terms(module, products))] += 1
    model = libsbml.readSBMLFromFile(str(Path(lang_petab) / "model.xml")).getModel()
    sbml, zero = collections.Counter(), 0
    for i in range(model.getNumReactions()):
        r = model.getReaction(i)
        k = libsbml.formulaToL3String(r.getKineticLaw().getMath()).split("*")[0].strip()
        if k == ZERO_RATE:
            zero += 1
            continue
        sbml[(k, tuple(sorted(x.getSpecies() for x in r.getListOfReactants())), tuple(sorted(x.getSpecies() for x in r.getListOfProducts())))] += 1
    assert zero == 6 and model.getParameter(ZERO_RATE).getValue() == 0.0 and ZERO_RATE not in load_petab(lang_petab).parameters.index
    assert mine == sbml and sum(mine.values()) == 663


def test_every_rate_equals_the_sbml_at_random_states(lang_petab):
    """The 124 time derivatives of the generated model equal the SBML's at random numbers of molecules and random parameters (the pore's area, 0.009, is in the rates)."""
    import roadrunner
    import tellurium as te
    from pyantigen.generate.antimony_utils import load_antimony_files

    module = _module()
    cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        subprocess.run([sys.executable, "Model_generate.py"], cwd=PROJECT, check=True, capture_output=True)
        mine = te.loada(load_antimony_files(MODEL, str(ROOT)))
    finally:
        os.chdir(cwd)
    problem = load_petab(lang_petab)
    ref = roadrunner.RoadRunner(str(problem.sbml_path))
    rng = np.random.default_rng(0)
    shared = set(ref.model.getGlobalParameterIds()) & set(mine.model.getGlobalParameterIds())
    assert len(shared) == 214
    sid = {s: _sbml_id(module, s) for _, _, s in module.species_ids()}
    assert len(sid) == 124
    for _ in range(2):
        for p, v in nominal_values(problem).items():
            if p in shared:
                v = float(v * 10 ** rng.uniform(-0.3, 0.3)) if v > 0 else 0.0
                ref[p] = v
                mine[p] = v
        for s, rid in sid.items():
            v = float(10 ** rng.uniform(3, 9))
            ref[rid] = v
            mine[s] = v
        got = dict(zip(mine.model.getFloatingSpeciesIds(), mine.getRatesOfChange()))
        for s, rid in sid.items():
            assert got[s] == pytest.approx(ref[f"{rid}'"], rel=1e-9, abs=1e-6), s


def test_pyantigen_matches_petab_at_nominal_and_at_random_parameters(lang_petab):
    """All 16 observables at 600 times and the log-likelihood equal PEtab's at the nominal parameters and at random ones (rate constants, initial amounts, offsets,
    scales and the noise parameters all move)."""
    r = compare(lang_petab, PROJECT, "Lang")
    assert r["n"] == 9600 and r["max_abs"] < 1e-5
    assert r["llh_pyantigen"] == pytest.approx(r["llh_petab"], rel=1e-6)
    problem = load_petab(lang_petab)
    nominal, table = nominal_values(problem), problem.parameters
    rng = np.random.default_rng(1)
    pars = {k: float(np.clip(nominal[k] * 10 ** rng.uniform(-0.3, 0.3), float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])))
            for k in table.index if table.loc[k, "estimate"] == 1}
    r = compare(lang_petab, PROJECT, "Lang", pars)
    assert r["max_abs"] < 1e-5
    assert abs(r["llh_petab"] - r["llh_pyantigen"]) < 1e-6 * abs(r["llh_petab"])


def test_the_observables_and_their_noise_are_petabs(lang_petab):
    """16 observables = 8 proteins x (nucleus, cytoplasm): offset + scale * the species that carry the protein, and noise = noiseParameter1 + noiseParameter2_<protein>_<tag> *
    observable. The nuclear E2F1 also counts the five promoter-bound complexes of unphosphorylated E2F."""
    module = _module()
    problem = load_petab(lang_petab)
    obs = problem.observables
    c = _Collector()
    module.Observables_Lang_PLOSComputBiol2024.build(c)
    assert len(c.rules) == 32
    for rule in c.rules[::2]:
        name, body = (s.strip() for s in rule.split(":="))
        sbml = obs.loc[name, "observableFormula"]
        mine = sorted(re.findall(r"\w+", body))
        want = sorted(re.findall(r"\w+", sbml))
        comp = "Nuc" if name.endswith("nuc_median") else "Cyt"
        assert mine[:0] == [] and sorted(_sbml_id(module, t) if "_" + comp in t and t not in ("o", "s") and t.endswith("_" + comp) else t for t in re.findall(r"\w+", body)) == want, name
    for rule in c.rules[1::2]:
        name, body = (s.strip() for s in rule.split(":="))
        short = name.removeprefix("noise_obs_").removesuffix("_median").replace("__", "_")
        assert body == f"noiseParameter1 + noiseParameter2_{short} * {name.removeprefix('noise_')}"
        assert re.sub(r"\s", "", obs.loc[name.removeprefix("noise_"), "noiseFormula"]).startswith(f"noiseParameter1+noiseParameter2_{short}*(")
    extra = {p[0]: p[4] for p in module.PROTEINS}
    assert len(extra["E2F1"]) == 5 and all(not e for k, e in extra.items() if k != "E2F1")


def test_the_data_and_the_condition_are_petabs(lang_petab):
    problem = load_petab(lang_petab)
    data = pd.read_csv(ROOT / "data" / f"{MODEL}.csv")
    meas = problem.measurements
    assert len(data) == 600 and list(data["condition"].unique()) == ["wt"] and int(data.drop(columns=["condition", "time"]).notna().sum().sum()) == len(meas) == 9600
    wide = meas.pivot(index="time", columns="observableId", values="measurement").reset_index().sort_values("time")
    for col in wide.columns[1:]:
        np.testing.assert_allclose(data.sort_values("time")[col].to_numpy(), wide[col].to_numpy(), rtol=1e-10)
    np.testing.assert_allclose(data.sort_values("time")["time"].to_numpy(), wide["time"].to_numpy(), rtol=1e-12)
    assert list(pd.read_csv(ROOT / "data" / f"{MODEL}_conditions.csv")["condition"]) == ["wt"]
    ic = pd.read_csv(ROOT / "antimony_models" / MODEL / f"{MODEL}_InitialConditions.csv")
    assert len(ic) == 124 and set(ic["InitialCondition"]) <= set(problem.parameters.index)


def test_the_fitted_parameters_are_petabs_estimated_ones(lang_petab, project_modules):
    """294 parameters with PEtab's bounds, the start PEtab's nominal values clipped into the bounds (three rate constants are 0 and one scale lies above its bound), the
    scales log10 for the rate constants and the positive initial amounts and linear for the rest, and PEtab's 11 Laplace priors (the two uniform ones are constants)."""
    problem = load_petab(lang_petab)
    table = problem.parameters
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Optimizer_settings import BOUNDS, OPTIMIZATION_Lang, OPTIMIZATION_Lang_amici, PRIORS
    est = table.index[table["estimate"] == 1]
    assert set(BOUNDS) == set(est) and len(BOUNDS) == 294
    assert all(BOUNDS[k] == (float(table.loc[k, "lowerBound"]), float(table.loc[k, "upperBound"])) for k in BOUNDS)
    nominal = nominal_values(problem)
    for k in BOUNDS:
        assert OPTIMIZATION_Lang.x0[k] == pytest.approx(min(max(nominal[k], BOUNDS[k][0]), BOUNDS[k][1]), rel=1e-12)
    scale = OPTIMIZATION_Lang.parameter_scale
    assert all(scale[k] == "log10" for k in BOUNDS if table.loc[k, "parameterScale"] == "log")
    assert all(scale[k] == ("log10" if BOUNDS[k][0] > 0 else "lin") for k in BOUNDS if k.startswith("ic_"))
    assert all(scale[k] == "lin" for k in BOUNDS if table.loc[k, "parameterScale"] == "lin" and not k.startswith("ic_"))
    assert sum(v == "log10" for v in scale.values()) >= 164
    priors = table[table["objectivePriorType"].notna()]
    assert sorted(p["param"] for p in PRIORS) == sorted(priors.index[priors["objectivePriorType"] == "laplace"]) and len(PRIORS) == 11
    assert set(priors["objectivePriorType"]) == {"laplace", "uniform"} and OPTIMIZATION_Lang_amici.optimizer_kwargs["analytic_gradient"]["priors"] is PRIORS


def test_uniform_prior_is_a_constant_of_the_objective(lang_petab):
    """PEtab's uniform prior on two scales: no gradient, and -log of the density 1 / (b - a) as a constant."""
    problem = load_petab(lang_petab)
    nll, const = prior_terms(problem)
    laplace_nll = sum(abs(float(nominal_values(problem)[p])) / float(problem.parameters.loc[p, "objectivePriorParameters"].split(";")[1].strip())
                      for p in problem.parameters.index[problem.parameters["objectivePriorType"] == "laplace"])
    assert nll == pytest.approx(laplace_nll, rel=1e-12)
    assert const == pytest.approx(sum(math.log(2 * float(problem.parameters.loc[p, "objectivePriorParameters"].split(";")[1])) for p in
                                      problem.parameters.index[problem.parameters["objectivePriorType"] == "laplace"]) + 2 * math.log(2e-10), rel=1e-9)


def test_objective_at_the_start_is_petabs_full_likelihood_without_priors(lang_petab):
    """16 blocks of per-point sigmas (read from the model's rules), 9,600 points, 294 parameters, no profiled sigma: the engine's NLL at the clipped start is the reference's
    full likelihood there (the RoadRunner objective has no priors; the AMICI one does)."""
    from compare_fits import score
    problem = load_petab(lang_petab)
    table = problem.parameters
    nominal = nominal_values(problem)
    x0 = {k: (min(max(nominal[k], float(table.loc[k, "lowerBound"])), float(table.loc[k, "upperBound"])) if table.loc[k, "estimate"] == 1 else nominal[k]) for k in nominal}
    sc = score(problem, x0, joint=True)
    assert sc["noise_model"] == "signal"                      # the noise depends on the signal: the full per-point likelihood, as for Raia and Liu
    proc = subprocess.run([sys.executable, "Model_run.py", "--optimize", "Lang", "--no-fit"], cwd=PROJECT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "16 block(s), 9600 points, k=294 parameters + 0 estimated sigma(s) = 294" in proc.stdout
    nll = float(re.search(r"concentrated NLL at optimum: (-?[\d.]+)", proc.stdout).group(1))
    assert nll == pytest.approx(sc["nll"] - sc["prior_nll"], abs=0.1)


def test_the_solver_outputs_are_the_measurement_times(lang_petab, project_modules):
    """The 600 measurement times (seconds, the frames of a movie: not a regular grid) are the output times. The block also carries start and end (the gradient reads them), and
    fixed-step output is set at the top of the settings: RoadRunner refuses explicit times with a variable step, and the engine's retry would then loosen the tolerances to 1e-9."""
    project_modules(PROJECT)
    import AntiGen_paths  # noqa: F401
    from Modules.Solver_settings import solver_settings_Lang
    settings = solver_settings_Lang({})
    block = settings["simulation_blocks"]["observe"]
    times = sorted(load_petab(lang_petab).measurements["time"].unique())
    assert len(times) == 600 and block["times"] == pytest.approx(times, rel=1e-12)
    assert block["start"] == 0.0 and block["end"] == pytest.approx(times[-1], rel=1e-12)
    assert settings["variable_step_size"] is False and settings["relative_tolerance"] == 1e-10
