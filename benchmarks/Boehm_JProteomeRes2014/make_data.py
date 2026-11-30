"""Write the Boehm data files: parameters.csv, InitialConditions.csv and the wide data csv (one column per observable; the three share their 16 times).

    python benchmarks/Boehm_JProteomeRes2014/make_data.py [PEtab dir]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PETAB = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / 'petab-benchmark-problems' / 'problems' / 'Boehm_JProteomeRes2014' / 'v1'
M = 'Boehm_JProteomeRes2014'

par = pd.read_csv(PETAB / 'parameters.tsv', sep='\t').set_index('parameterId')
# parameters.csv: the two volumes, PEtab's nominal values (the six estimated rate constants, and ratio and specC17, fixed there), and three numbers the SBML writes into its rules:
# the total concentration of STAT5 (207.6) and the Epo signal's amplitude (1.25e-7)
rows = [('V_Cyt', 1.4, 'volume of compartment cyt'), ('V_Nuc', 0.45, 'volume of compartment nuc')]
names = ['Epo_degradation_BaF3', 'k_exp_hetero', 'k_exp_homo', 'k_imp_hetero', 'k_imp_homo', 'k_phos', 'ratio', 'specC17']
rows += [(p, float(par.loc[p, 'nominalValue']), 'fixed in PEtab' if par.loc[p, 'estimate'] == 0 else '') for p in names]
rows += [('STAT5_total', 207.6, 'the SBML initial assignments: STAT5A = STAT5_total * ratio, STAT5B = STAT5_total * (1 - ratio)'), ('Epo_0', 1.25e-07, 'the SBML rule: Epo = Epo_0 * exp(-Epo_degradation_BaF3 * t)')]
out = ROOT / 'antimony_models' / M
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows, columns=['Parameter', 'Value', 'Comment']).assign(Units='')[['Parameter', 'Value', 'Units', 'Comment']].to_csv(out / f'{M}_parameters.csv', index=False)

# initial amounts: the SBML's initial concentrations (assignments of ratio) times the cytosol's volume
ic = [('STAT5A_Cyt', 'STAT5_total * ratio * V_Cyt'), ('STAT5B_Cyt', 'STAT5_total * (1 - ratio) * V_Cyt'), ('pApB_Cyt', 0.0), ('pApA_Cyt', 0.0), ('pBpB_Cyt', 0.0),
      ('nucpApA_Nuc', 0.0), ('nucpApB_Nuc', 0.0), ('nucpBpB_Nuc', 0.0)]
pd.DataFrame(ic, columns=['Species', 'InitialCondition']).assign(Units='', Comment='')[['Species', 'InitialCondition', 'Units', 'Comment']].to_csv(out / f'{M}_InitialConditions.csv', index=False)

meas = pd.read_csv(PETAB / 'measurements.tsv', sep='\t')
wide = meas.pivot(index='time', columns='observableId', values='measurement').reset_index()
assert len(wide) == 16 and wide.drop(columns='time').notna().all().all() and len(meas) == 48
wide[['time', 'pSTAT5A_rel', 'pSTAT5B_rel', 'rSTAT5A_rel']].to_csv(ROOT / 'data' / f'{M}.csv', index=False)
print(len(meas), 'measurements')
