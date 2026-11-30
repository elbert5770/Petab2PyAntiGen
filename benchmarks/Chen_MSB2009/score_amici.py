"""Score every fit in benchmarks/Chen_MSB2009/fits with PEtab's own objective through AMICI (the PEtab importer, no PyAntiGen), and write the dense curves for the plots.

RoadRunner cannot integrate the fitted parameter vectors (CVODE does not return), so the reference of compare_fits for this problem is AMICI: benchmarks/Chen_MSB2009/scores_amici.json (label -> nll,
neg_log_l, in the same conventions as compare_fits.score) and benchmarks/Chen_MSB2009/curves/<label>.csv (condition, observable, time, simulation).
Usage (WSL / Linux, the venv with petab and AMICI): python benchmarks/Chen_MSB2009/score_amici.py <empty output dir for the compiled model>
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import petab.v1 as petab
import amici
from amici.importers.petab.v1 import import_petab_problem
from amici.sim.sundials.petab.v1 import simulate_petab, RDATAS

import os

ROOT = Path(__file__).resolve().parents[2]
D = str(Path(os.environ.get('PETAB_BENCHMARK_DIR', ROOT.parent / 'petab-benchmark-problems')) / 'problems' / 'Chen_MSB2009' / 'v1') + '/'
prob = petab.Problem.from_yaml(D + 'problem.yaml')
model = import_petab_problem(prob, output_dir=sys.argv[1], model_name='Chen_score', generate_sensitivity_code=False)
meas = prob.measurement_df
N = len(meas)
obs_ids = list(model.get_observable_ids())
pt = prob.parameter_df
nominal = {k: float(v) for k, v in pt['nominalValue'].items() if pt.loc[k, 'estimate'] == 1}
out = ROOT / 'benchmarks' / 'Chen_MSB2009'
(out / 'curves').mkdir(exist_ok=True)


def solver(rtol, atol):
    s = model.create_solver()
    s.set_sensitivity_order(amici.sim.sundials.SensitivityOrder.none)
    s.set_max_steps(2000000)
    s.set_relative_tolerance(rtol)
    s.set_absolute_tolerance(atol)
    return s


def evaluate(params):
    for rtol, atol in ((1e-8, 1e-12), (1e-6, 1e-9), (1e-5, 1e-8), (1e-4, 1e-7)):
        ret = simulate_petab(prob, amici_model=model, solver=solver(rtol, atol), problem_parameters=params, scaled_parameters=False)
        if all(r.status == 0 for r in ret[RDATAS]) and np.isfinite(ret['llh']):
            return ret, (rtol, atol)
    return None, None


scores = {}
sources = {'published': nominal}
for p in sorted((out / 'fits').glob('*.json')):
    f = json.loads(p.read_text(encoding='utf-8'))
    sources[f['label']] = {k: v for k, v in f['params'].items() if k in nominal}
for label, params in sources.items():
    ret, tol = evaluate(params)
    if ret is None:
        scores[label] = {'nll': None, 'neg_log_l': None, 'solver': None}
        print(f'RESULT {label}: AMICI cannot integrate', flush=True)
        continue
    nlogl = -float(ret['llh'])
    scores[label] = {'nll': nlogl - N / 2 * math.log(2 * math.pi), 'neg_log_l': nlogl, 'solver': f'AMICI rtol {tol[0]:g} atol {tol[1]:g}'}
    print(f'RESULT {label}: NLL {scores[label]["nll"]:.4f}  -logL {nlogl:.4f}  ({scores[label]["solver"]})', flush=True)
    # dense curves: 120 points from 1800 s to 9000 s
    s = solver(*tol)
    # a dense grid through a temporary measurement table
    grid = np.unique(np.concatenate([np.linspace(1800, 9000, 145), [1800.5, 1801, 1805, 1810, 1820, 1840, 1880]]))
    tmp = pd.DataFrame([{'observableId': o, 'simulationConditionId': c, 'time': float(t), 'measurement': 0.0, 'noiseParameters': 1.0,
                         'observableParameters': {'AKT_PP': 'AKT_t', 'ERB_B1_P_tot': 'EGFR_t', 'ERK_PP': 'ERK_t'}[o]}
                        for c in prob.condition_df.index for o in obs_ids for t in grid])
    saved = prob.measurement_df
    prob.measurement_df = tmp
    try:
        ret2 = simulate_petab(prob, amici_model=model, solver=s, problem_parameters=params, scaled_parameters=False)
        lines = []
        for r in ret2[RDATAS]:
            ts = np.asarray(r.ts)
            y = np.asarray(r.y)
            for k, o in enumerate(obs_ids):
                for i, t in enumerate(ts):
                    lines.append((r.id, o, float(t), float(y[i, k])))
        pd.DataFrame(lines, columns=['condition', 'observable', 'time', 'simulation']).drop_duplicates(['condition', 'observable', 'time']).to_csv(out / 'curves' / f'{label}.csv', index=False)
    finally:
        prob.measurement_df = saved
(out / 'scores_amici.json').write_text(json.dumps(scores, indent=1), encoding='utf-8')
print('RESULT wrote scores for', len(scores), 'parameter vectors', flush=True)
