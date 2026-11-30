"""Write the Blasi data files: parameters.csv, InitialConditions.csv and the data csv (the natural log of the 18 replicate measurements of each observable, all at the steady state).

    python benchmarks/Blasi_CellSystems2016/make_data.py [PEtab dir]

PEtab measures at time = inf (the steady state); the project simulates to T_STEADY (problems/Blasi_CellSystems2016/Modules/Solver_settings.py) and the data rows carry that time.
"""
import math
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Blasi_CellSystems2016' / 'v1'
M = 'Blasi_CellSystems2016'
T_STEADY = 1e5                                           # keep equal to Solver_settings.T_STEADY (a test checks it)

from antimony_modules.Histone.h4_acetylation_Blasi_CellSystems2016 import states, MEASURED   # noqa: E402

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
rates = ['a_basal', 'a_k8', 'a_k5_k5k12', 'a_k12_k5k12', 'a_k16_k12k16', 'a_k5k12_k5k8k12', 'a_k12k16_k8k12k16', 'a_k8k12k16_4ac']
rows = [('V_Default', 1.0, 'volume of the compartment')] + [(p, float(par.loc[p, 'nominalValue']), '') for p in rates] + [('d', float(par.loc['d', 'nominalValue']), 'deacetylation rate, fixed in PEtab')]
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)
ic = [(f'x_{s}_Default', 1.0 if s == '0ac' else 0.0) for s in states()]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
assert set(meas['time'].astype(str)) == {'inf'} and set(meas['noiseParameters']) == {'sigma'}
cols = {}
for state in MEASURED:
    values = [math.log(v) for v in meas.loc[meas['observableId'] == f'observable_{state}', 'measurement']]
    cols[f'observable_{state}'] = values + [float('nan')] * (18 - len(values))            # three observables have 12 replicates, the others 18
data = pd.DataFrame({'time': [T_STEADY] * 18, **cols})
data.to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements', int(data.drop(columns='time').notna().sum().sum()), 'numbers')
