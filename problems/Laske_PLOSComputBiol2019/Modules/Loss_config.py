import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise: each observable's estimated standard deviation (shared by every measurement of its group: sigma_RM5, sigma_RV, sigma_RC, sigma_Vrel, and
# scale_sigma_FracNucInt times a constant for the nuclear fractions). It is the model's own rule noise_<observable> (the module), read at every data time as the
# sigma of that point: ``noise_variable``; the five estimated sigmas are fitted like any other parameter.

_DATA = os.path.join(REPO_ROOT, "data", "Laske_PLOSComputBiol2019.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for: the columns of its rows that are not blank."""
    df = pd.read_csv(_DATA)
    df = df[df["condition"] == label].drop(columns=["condition", "time"])
    return tuple(c for c in df.columns if df[c].notna().any())


def no_optimization(replicate):
    return {}


def Laske_loss_config(replicate):
    """PEtab's observables (rules of the model), each with the sigma its own rule gives."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "noise_variable":    f"noise_{name}",
    } for name in measured(label)]}
