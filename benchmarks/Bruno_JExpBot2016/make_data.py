"""Write the Bruno data files: parameters.csv, InitialConditions.csv, the wide data csv (a `condition` column: `emit` handles one condition only) and the conditions table.

    python benchmarks/Bruno_JExpBot2016/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Bruno_JExpBot2016' / 'v1'
M = 'Bruno_JExpBot2016'

# parameters.csv: the SBML's own parameters (V_Cyt, the rate constants, the multipliers, the init_ amounts) at PEtab's nominal values, plus the estimated names the conditions refer to
par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
sbml_order = ['init_b10', 'init_bcar', 'init_bcry', 'init_ohb10', 'init_zea', 'k5', 'kb1', 'kb2', 'kc1', 'kc2', 'kc4',
              'k5_multiplier', 'kb1_multiplier', 'kb2_multiplier', 'kc1_multiplier', 'kc2_multiplier', 'kc4_multiplier']
rows = [('V_Cyt', 1.0, 'volume of compartment cyt')]
for p in sbml_order:
    rows.append((p, float(par.loc[p, 'nominalValue']) if p in par.index else 0.0, 'set by each condition' if p.startswith(('init_', 'k')) and ('multiplier' in p or p.startswith('init_')) else ''))
for p in par.index:
    if p not in sbml_order:
        rows.append((p, float(par.loc[p, 'nominalValue']), 'estimated: a condition uses it' if p.startswith(('init_', 'szea')) else ''))
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)

ic = [('bcar_Cyt', 'init_bcar'), ('bcry_Cyt', 'init_bcry'), ('b10_Cyt', 'init_b10'), ('bio_Cyt', 0.0), ('ohb10_Cyt', 'init_ohb10'), ('ohbio_Cyt', 0.0), ('zea_Cyt', 'init_zea')]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)

# conditions: the numbers and the names of estimated parameters PEtab's conditions.tsv assigns
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t').drop(columns='conditionName').rename(columns={'conditionId': 'condition'})
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

# the wide data: one row per condition and time, a column per observable and a sigma_<observable> beside it
meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
wide = meas.pivot_table(index=['simulationConditionId', 'time'], columns='observableId', values=['measurement', 'noiseParameters'], aggfunc='first')
obs = ['ob10', 'obcar', 'obcry', 'oohb10', 'ozea']
data = pd.DataFrame({'condition': [i[0] for i in wide.index], 'time': [i[1] for i in wide.index]})
for o in obs:
    data[o] = wide[('measurement', o)].values if ('measurement', o) in wide.columns else float('nan')
for o in obs:
    data[f'sigma_{o}'] = wide[('noiseParameters', o)].values if ('noiseParameters', o) in wide.columns else float('nan')
data.to_csv(ROOT / 'data' / f'{M}.csv', index=False)
assert int(data[obs].notna().sum().sum()) == len(meas) == 77
assert not any(meas['observableId'] == 'obio')
