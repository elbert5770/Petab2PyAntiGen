import functools
import os

import pandas as pd

from antimony_modules.Signaling.insulin_receptor_Brannmark_JBC2010 import observable_ids
from AntiGen_paths import REPO_ROOT

# PEtab estimates four noise parameters, one for each data series: sigmaY1TimR (IR phosphorylation after 100 nM), sigmaY2TimR (IRS1 phosphorylation after 100 nM), sigmaY2Step (IRS1 after the two
# steps) and sigmaYDosR (IRS1 at 10 minutes, seven doses). Each is one profiled sigma: the series carries its own "sigma_pool" and every loss element the same "sigma_block" (Optimizer_settings.py),
# so the seven dose conditions share sigmaYDosR (one point each) and the others have their one.
SIGMA = {"IR1_P_1Step": "sigmaY1TimR", "IRS1_P_1Step": "sigmaY2TimR", "IRS1_P_2Step": "sigmaY2Step", "IRS1_P_DosR": "sigmaYDosR"}

_DATA = os.path.join(REPO_ROOT, "data", "Brannmark_JBC2010.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The data series a condition has values for."""
    df = pd.read_csv(_DATA)
    df = df[df["condition"] == label]
    return tuple(name for name in observable_ids() if df[name].notna().any())


def no_optimization(replicate):
    return {}


def Brannmark_loss_config(replicate):
    """PEtab's observables, each a rule of the model, with the noise parameter of its series."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "sigma_pool":        SIGMA[name],
    } for name in measured(label)]}
