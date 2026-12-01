"""Write the Beer data files: parameters.csv, InitialConditions.csv, the conditions table and the data csv (one row per condition and time, 714 times each).

    python benchmarks/Beer_MolBioSystems2014/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Beer_MolBioSystems2014' / 'v1'
M = 'Beer_MolBioSystems2014'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t', dtype=str).drop(columns='conditionName').rename(columns={'conditionId': 'condition'})
# parameters.csv: the compartment, the six model parameters a condition sets (their values are those of the first condition at PEtab's nominal values; every condition overrides them), the culture's
# initial value, and the estimated parameters that the conditions name (the sigmas are profiled by the engine)
first = cond.iloc[0]
rows = [('V_Medium', 1.0, 'volume of the compartment')]
for p in ('Bacmax', 'beta', 'kdegi', 'kdim', 'ksyn', 'tau'):
    rows.append((p, float(par.loc[first[p], 'nominalValue']), 'set by each condition'))
rows.append(('init_Bac', float(par.loc['init_Bac', 'nominalValue']), 'estimated'))
for p in par.index:
    if p.startswith('sd_') or p == 'init_Bac':
        continue
    rows.append((p, float(par.loc[p, 'nominalValue']), 'estimated: a condition uses it'))
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)
ic = [('Bac_Medium', 'init_Bac'), ('Glu_Medium', 10.0), ('cGlu_Medium', 0.0), ('Ind_Medium', 0.0)]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
assert set(meas['observableId']) == {'Bacnorm', 'IndconcNormRange'} and meas['observableParameters'].isna().all()
wide = meas.pivot_table(index=['simulationConditionId', 'time'], columns='observableId', values='measurement', aggfunc='first').reset_index()
wide = wide.rename(columns={'simulationConditionId': 'condition'})
order = {c: i for i, c in enumerate(cond['condition'])}
wide = wide.sort_values(by=['condition', 'time'], key=lambda s: s.map(order) if s.name == 'condition' else s).reset_index(drop=True)
wide[['condition', 'time', 'Bacnorm', 'IndconcNormRange']].to_csv(ROOT / 'data' / f'{M}.csv', index=False)
assert len(wide) == 19 * 714 and len(meas) == 2 * len(wide)
print(len(meas), 'measurements', len(wide), 'rows')
