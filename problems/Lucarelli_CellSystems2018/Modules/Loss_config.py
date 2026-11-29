import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise: 53 observables (the percentages and the receptor) have a declared sigma, 5 unless listed here; the 12 gene observables (log10) each have an
# estimated sd_<gene>_nExpID100 shared by every condition that measures the gene: a profiled sigma, pooled across the conditions by the loss elements'
# "sigma_block" (Optimizer_settings.py).
SIGMA_OTHER = {'S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1': 15.0, 'S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10': 1.0, 'S23IP_tS3_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10': 1.0, 'S4IP_tS4_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1': 15.0, 'TGFbR_PL_PN_TGFbR_hepa16_nExpID11': 0.092}

_DATA = os.path.join(REPO_ROOT, "data", "Lucarelli_CellSystems2018.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for."""
    df = pd.read_csv(_DATA, usecols=["condition", "observable"])
    return tuple(dict.fromkeys(df.loc[df["condition"] == label, "observable"]))


def no_optimization(replicate):
    return {}


def Lucarelli_loss_config(replicate):
    """The observables a condition measured, each with its declared sigma, or (a gene) a profiled one."""
    label = replicate["Label"]
    entries = []
    for name in measured(label):
        entry = {"observed_variable": name, "data_column": name, "time_column": "time", "data_dict_key": label}
        if not name.endswith("_gene_expression_OE_nExpID100"):
            entry.update({"sigma_method": "fixed", "sigma_value": SIGMA_OTHER.get(name, 5.0)})
        entries.append(entry)
    return {"observables": entries}
