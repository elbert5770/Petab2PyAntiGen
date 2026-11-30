"""Write the Brannmark data files: parameters.csv, InitialConditions.csv, the conditions table and the wide data csv (a `condition` column: `emit` handles one condition only).

    python benchmarks/Brannmark_JBC2010/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import libsbml
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Brannmark_JBC2010' / 'v1'
M = 'Brannmark_JBC2010'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
model = libsbml.readSBMLFromFile(str(PETAB / 'model.xml')).getModel()

# parameters.csv: the SBML's rate constants at PEtab's nominal values, the four scales of the observables, and the two insulin levels (0 in the pre-equilibration; events switch them on)
rates = ['k1a', 'k1aBasic', 'k1b', 'k1c', 'k1d', 'k1e', 'k1f', 'k1g', 'k1r', 'k21', 'k22', 'k3', 'km2', 'km3']
scales = ['k_IRP_1Step', 'k_IRSiP_1Step', 'k_IRSiP_2Step', 'k_IRSiP_DosR']
rows = [('V_Cyt', 1.0, 'volume of compartment cyt')]
rows += [(p, float(par.loc[p, 'nominalValue']), '') for p in rates + scales]
rows += [('insulin_level_1', 0.0, 'set by an event: the first insulin dose'), ('insulin_level_2', 0.0, 'set by an event: the second insulin dose')]
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)

# initial amounts: the SBML's (its steady state at its own parameters; every condition is pre-equilibrated from them); the compartment has volume 1
ic = [(f'{s.getId()}_Cyt', s.getInitialConcentration()) for s in model.getListOfSpecies()]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)

cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t').drop(columns='conditionName').rename(columns={'conditionId': 'condition'})
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

# measurements: one column per data series (an observable with its own scale parameter)
meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
series = {('IR1_P', 'k_IRP_1Step'): 'IR1_P_1Step', ('IRS1_P', 'k_IRSiP_1Step'): 'IRS1_P_1Step', ('IRS1_P', 'k_IRSiP_2Step'): 'IRS1_P_2Step', ('IRS1_P_DosR', 'k_IRSiP_DosR'): 'IRS1_P_DosR'}
meas['series'] = [series[(o, k)] for o, k in zip(meas['observableId'], meas['observableParameters'])]
wide = meas.pivot_table(index=['simulationConditionId', 'time'], columns='series', values='measurement', aggfunc='first')
data = wide.reset_index().rename(columns={'simulationConditionId': 'condition'})[['condition', 'time'] + list(series.values())]
data.to_csv(ROOT / 'data' / f'{M}.csv', index=False)
assert int(data[list(series.values())].notna().sum().sum()) == len(meas) == 43
print(data.to_string())
