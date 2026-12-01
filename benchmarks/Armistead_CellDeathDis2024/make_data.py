"""Write the Armistead data files: parameters.csv, InitialConditions.csv, the conditions table and the data csv (one row per condition, time and replicate).

    python benchmarks/Armistead_CellDeathDis2024/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Armistead_CellDeathDis2024' / 'v1'
M = 'Armistead_CellDeathDis2024'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t').drop(columns='conditionName').rename(columns={'conditionId': 'condition'})
SPECIES = ['Sphinga', 'Cer', 'Sphingo', 'S1P']
# parameters.csv: the compartment, the switch and starting concentrations a condition sets (the first condition's values: every replicate overrides them) and PEtab's 14 estimated parameters, the four
# noise proportions among them (they are parameters of the model's noise rules)
first = cond.iloc[0]
rows = [('V_Cell', 1.0, 'volume of the compartment'), ('S_on', float(first['S_on']), 'set by each condition')]
rows += [(f'init_{s}', float(first[s]), 'set by each condition') for s in SPECIES]
rows += [(p, float(par.loc[p, 'nominalValue']), 'estimated') for p in par.index]
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)
ic = [(f'{s}_Cell', f'init_{s} * V_Cell') for s in SPECIES]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
meas['k'] = meas.groupby(['simulationConditionId', 'time', 'observableId']).cumcount()          # replicates of a time: a row each
wide = meas.pivot(index=['simulationConditionId', 'time', 'k'], columns='observableId', values='measurement').reset_index()
order = {c: i for i, c in enumerate(cond['condition'])}
wide = wide.rename(columns={'simulationConditionId': 'condition'}).sort_values(by=['condition', 'time', 'k'], key=lambda s: s.map(order) if s.name == 'condition' else s)
wide[['condition', 'time'] + [f'{s}_obs' for s in SPECIES]].to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements', len(wide), 'rows')
