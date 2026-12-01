"""Write the Bachmann data files: parameters.csv, InitialConditions.csv, the conditions table and the long data csv (condition, time, observable series, measurement).

    python benchmarks/Bachmann_MSB2011/make_data.py [PEtab dir]

The measurements of a log10 observable are stored as their log10 (the engine compares on that scale, which is PEtab's); ``observable_pSTAT5B_rel`` is linear.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Bachmann_MSB2011' / 'v1'
M = 'Bachmann_MSB2011'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
cond = pd.read_csv(PETAB / 'conditions.tsv', sep='\t').drop(columns='conditionName').rename(columns={'conditionId': 'condition'})
COND_PARAMS = [c for c in cond.columns if c != 'condition']

# parameters.csv: the two volumes, the model's parameters at PEtab's nominal values, the eight a condition sets (the first condition's values: every replicate overrides them), the offsets and
# scales of the readouts, and the two noise parameters that are fitted like the others (``sd_STAT5_au`` and ``sd_pSTAT5_socs3oe``: the other ten are profiled by the engine)
rows = [('V_Cyt', 0.4, 'volume of compartment cyt'), ('V_Nuc', 0.275, 'volume of compartment nuc')]
model = ['CISEqc', 'CISEqcOE', 'CISInh', 'CISRNADelay', 'CISRNAEqc', 'CISRNATurn', 'CISTurn', 'EpoRActJAK2', 'EpoRCISInh', 'EpoRCISRemove', 'JAK2ActEpo', 'JAK2EpoRDeaSHP1', 'SHP1ActEpoR',
         'SHP1Dea', 'SHP1ProOE', 'SOCS3Eqc', 'SOCS3EqcOE', 'SOCS3Inh', 'SOCS3RNADelay', 'SOCS3RNAEqc', 'SOCS3RNATurn', 'SOCS3Turn', 'STAT5ActEpoR', 'STAT5ActJAK2', 'STAT5Exp', 'STAT5Imp',
         'init_EpoRJAK2', 'init_SHP1', 'init_STAT5']
for p in model:
    rows.append((p, float(par.loc[p, 'nominalValue']), 'fixed in PEtab' if par.loc[p, 'estimate'] == 0 else ''))
for p in COND_PARAMS:
    rows.append((p, float(cond.iloc[0][p]), 'set by each condition'))
for p in par.index:
    if p.startswith(('offset_', 'scale')):
        rows.append((p, float(par.loc[p, 'nominalValue']), 'readout'))
rows += [('sd_STAT5_au', float(par.loc['sd_STAT5_au', 'nominalValue']), 'noise of pSTAT5 and tSTAT5 (fitted, not profiled)'),
         ('sd_pSTAT5_socs3oe', float(par.loc['sd_pSTAT5_socs3oe', 'nominalValue']), 'extra noise of pSTAT5 with SOCS3 over-expressed (fitted)')]
assert len({r[0] for r in rows}) == len(rows)
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)

# initial amounts: the SBML's initial concentrations (expressions of the parameters) times the volume of the compartment
V = 'V_Cyt'
ic = [('EpoRJAK2_Cyt', f'init_EpoRJAK2 * {V}'), ('EpoRpJAK2_Cyt', 0.0), ('p1EpoRpJAK2_Cyt', 0.0), ('p2EpoRpJAK2_Cyt', 0.0), ('p12EpoRpJAK2_Cyt', 0.0),
      ('EpoRJAK2_CIS_Cyt', f'init_EpoRJAK2_CIS * {V}'), ('SHP1_Cyt', f'init_SHP1 * (init_SHP1_multiplier * SHP1ProOE + 1) * {V}'), ('SHP1Act_Cyt', 0.0),
      ('STAT5_Cyt', f'init_STAT5 * {V}'), ('pSTAT5_Cyt', 0.0), ('npSTAT5_Nuc', 0.0)]
ic += [(f'CISnRNA{i}_Nuc', 0.0) for i in range(1, 6)] + [('CISRNA_Cyt', 0.0), ('CIS_Cyt', f'init_CIS_multiplier * CISEqc * CISEqcOE * {V}')]
ic += [(f'SOCS3nRNA{i}_Nuc', 0.0) for i in range(1, 6)] + [('SOCS3RNA_Cyt', 0.0), ('SOCS3_Cyt', f'init_SOCS3_multiplier * SOCS3EqcOE * SOCS3Eqc * {V}')]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)
cond.to_csv(ROOT / 'data' / f'{M}_conditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
assert meas['preequilibrationConditionId'].isna().all()


def series_of(row):
    """The rule's name for a measurement row: ``observable_<observable>_<series>``, the series being what follows ``scale_<readout>_`` in the row's scale parameter (none for a readout without one)."""
    obs = row['observableId']
    params = str(row['observableParameters'])
    if params == 'nan' or obs.startswith(('observable_CISRNA', 'observable_SOCS3RNA')) or obs == 'observable_pSTAT5B_rel':
        return obs
    return f"{obs}_{params.split(';')[-1].split('_', 2)[2]}"


meas['rule'] = meas.apply(series_of, axis=1)
meas['value'] = np.where(meas['observableId'] == 'observable_pSTAT5B_rel', meas['measurement'], np.log10(meas['measurement']))
order = {c: i for i, c in enumerate(cond['condition'])}
long = meas.rename(columns={'simulationConditionId': 'condition', 'rule': 'observable'})[['condition', 'time', 'observable', 'value']].rename(columns={'value': 'measurement'})
long = long.sort_values(by=['condition', 'time'], key=lambda s: s.map(order) if s.name == 'condition' else s, kind='stable').reset_index(drop=True)
long.to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements,', long['observable'].nunique(), 'series')
