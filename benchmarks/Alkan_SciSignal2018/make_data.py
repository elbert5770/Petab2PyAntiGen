"""Write the Alkan data files: parameters.csv, InitialConditions.csv, the conditions table and the data csv (one row per condition, time and replicate).

    python benchmarks/Alkan_SciSignal2018/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Alkan_SciSignal2018' / 'v1'
M = 'Alkan_SciSignal2018'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t').drop(columns='conditionName', errors='ignore').rename(columns={'conditionId': 'condition'})
DRUGS = ['Dox_level', 'Gem_level', 'SN38_level']
assert list(cond.columns) == ['condition'] + DRUGS

# parameters.csv: the compartment, the three drug levels a condition sets (the first condition's values: every replicate overrides them), the dephosphorylation rate that the SBML writes as 1 / 24, and PEtab's
# parameters of the model at their nominal values (fixed and estimated), the scales of the readouts among them. The twelve sd_* are the declared noise of the loss, not parameters of the model.
rows = [('V_Well', 1.0, 'volume of the compartment'), *[(d, float(cond.iloc[0][d]), 'set by each condition') for d in DRUGS], ('r_decay', 1 / 24, 'decay of the phospho-forms (1 / 24 per hour)')]
for p in par.index:
    if p.startswith('sd_'):
        continue
    rows.append((p, float(par.loc[p, 'nominalValue']), 'estimated' if par.loc[p, 'estimate'] == 1 else 'fixed in PEtab'))
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)

# initial amounts: the SBML's initial assignments (concentrations) times the volume; the other species start at 0
import importlib.util
spec = importlib.util.spec_from_file_location('alkan_module', ROOT / 'antimony_modules' / 'Oncology' / 'dna_damage_response_Alkan_SciSignal2018.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
V = 'V_Well'
expr = {'Space': f'init_Space * {V}', 'Cells': f'init_Cells * (init_Cells_Cycle_G2_rel - 1) * (init_Cells_Cycle_S_rel - 1) * {V}', 'Cells_Cycle_S': f'init_Cells * init_Cells_Cycle_S_rel * {V}',
        'Cells_Cycle_G2': f'-init_Cells * init_Cells_Cycle_G2_rel * (init_Cells_Cycle_S_rel - 1) * {V}'}
ic = [(f'{s}_Well', expr.get(s, 0.0)) for s in module.SPECIES]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
assert meas['preequilibrationConditionId'].isna().all()
meas['k'] = meas.groupby(['simulationConditionId', 'time', 'observableId']).cumcount()          # replicates of a time: a row each
wide = meas.pivot(index=['simulationConditionId', 'time', 'k'], columns='observableId', values='measurement').reset_index()
order = {c: i for i, c in enumerate(cond['condition'])}
wide = wide.rename(columns={'simulationConditionId': 'condition'}).sort_values(by=['condition', 'time', 'k'], key=lambda s: s.map(order) if s.name == 'condition' else s)
wide[['condition', 'time'] + list(module.OBSERVABLES)].to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements', len(wide), 'rows')
