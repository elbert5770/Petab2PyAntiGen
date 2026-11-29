import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise: sigma = s_<dataset> * s_pRII_global * rho_pRII_Microscopy (the pRII microscope), s_pRII_Western * rho_pRII_Western, s_Calpha_global * rho_Calpha_Microscopy: a
# product of fitted parameters, no signal in it. It is the model's own rule noise_<observable> (the module), read at every data time as the sigma of that point:
# ``noise_variable``; the parameters are fitted like any other.

_DATA = os.path.join(REPO_ROOT, "data", "Isensee_JCB2018.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for."""
    df = pd.read_csv(_DATA).query("condition == @label").drop(columns=["condition", "time"]).dropna(axis=1, how="all")
    return tuple(df.columns)


def no_optimization(replicate):
    return {}


def Isensee_loss_config(replicate):
    """The observable this condition measures, with the sigma its own rule gives."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "noise_variable":    f"noise_{name}",
    } for name in measured(label)]}
