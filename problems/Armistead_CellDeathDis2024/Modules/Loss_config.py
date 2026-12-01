import functools
import os

import pandas as pd

from antimony_modules.Metabolism.sphingolipid_Armistead_CellDeathDis2024 import observable_ids
from AntiGen_paths import REPO_ROOT

# PEtab's noise is proportional to the signal, ``sigma = sd_<observable> * <observable>``, the four sd estimated and shared by both conditions: the model's own rule noise_<observable> (the module), read at
# every data time as the sigma of that point (``noise_variable``). The sd parameters are fitted like the rate constants, nothing is profiled.

_DATA = os.path.join(REPO_ROOT, "data", "Armistead_CellDeathDis2024.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for."""
    df = pd.read_csv(_DATA)
    df = df[df["condition"] == label]
    return tuple(name for name in observable_ids() if df[name].notna().any())


def no_optimization(replicate):
    return {}


def Armistead_loss_config(replicate):
    """PEtab's observables, each with the sigma its own rule gives."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "noise_variable":    f"noise_{name}",
    } for name in measured(label)]}
