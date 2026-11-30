"""Write the Bertozzi data files: parameters.csv, InitialConditions.csv, the conditions table and the data csv (one row per condition and day).

    python benchmarks/Bertozzi_PNAS2020/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Bertozzi_PNAS2020' / 'v1'
M = 'Bertozzi_PNAS2020'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t', dtype=str).rename(columns={'conditionId': 'condition'})
# parameters.csv: the compartment, the four model parameters a condition sets (their values here are those of the first condition at PEtab's nominal values; every condition overrides them) and the
# estimated parameters of the two states that the conditions name
first = cond.iloc[0]
value = lambda token: float(par.loc[token, 'nominalValue']) if token in par.index else float(token)               # noqa: E731
rows = [('V_Compartment', 1.0, 'volume of the compartment'), ('beta_N', 0.0, 'a rule: R0_ * gamma_ / N_')]
for p in ('N_', 'I0_', 'R0_', 'gamma_'):
    rows.append((p, value(first[p]), 'set by each condition'))
for p in par.index:
    if p.startswith('sd_'):
        continue                                                      # profiled by the engine
    rows.append((p, float(par.loc[p, 'nominalValue']), 'estimated: a condition uses it'))
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)
ic = [('S__Compartment', 'N_ - I0_'), ('I__Compartment', 'I0_'), ('R__Compartment', 0.0)]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
rows = []
for c in cond['condition']:
    block = meas[meas['simulationConditionId'] == c]
    obs = block['observableId'].iloc[0]
    for t, y in zip(block['time'], block['measurement']):
        rows.append({'condition': c, 'time': t, obs: y})
data = pd.DataFrame(rows)[['condition', 'time', 'y_I_CA', 'y_I_NY']]
data.to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements', int(data[['y_I_CA', 'y_I_NY']].notna().sum().sum()), 'numbers')
