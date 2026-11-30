"""Write the Borghans data files: parameters.csv, InitialConditions.csv and the data csv (the log10 of the measurements: PEtab's observable is log10-transformed).

    python benchmarks/Borghans_BiophysChem1997/make_data.py [PEtab dir]
"""
import math
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Borghans_BiophysChem1997' / 'v1'
M = 'Borghans_BiophysChem1997'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
# parameters.csv: the SBML's parameters at PEtab's nominal values, the observable's offset and scale, and the two compartments with species (the extracellular one has none)
names = ['K2', 'K_par', 'Ka', 'Kd', 'Kf', 'Kp', 'Ky', 'Kz', 'Vd', 'Vm2', 'Vm3', 'Vp', 'beta_par', 'epsilon_par', 'init_A_state', 'init_Y_state', 'init_Z_state', 'n_par', 'offset', 'scale', 'v0', 'v1']
rows = [('V_Cytosol', 1.0, 'volume of compartment cytosol'), ('V_Intravesicular', 1.0, 'volume of compartment intravesicular')]
rows += [(p, float(par.loc[p, 'nominalValue']), 'initial amount (estimated)' if p.startswith('init_') else '') for p in names]
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)
ic = [('Z_state_Cytosol', 'init_Z_state'), ('Y_state_Intravesicular', 'init_Y_state'), ('A_state_Cytosol', 'init_A_state')]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
assert set(meas['observableId']) == {'Ca'} and meas['time'].is_unique
pd.DataFrame({'time': meas['time'], 'Ca': [math.log10(m) for m in meas['measurement']]}).to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements')
