import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise is a number on every measurement (measurements.tsv: noiseParameters = 0.67, 0.69, ...): a declared sigma per point, in the data
# file next to the measurement (sigma_<observable>) and named as the observable's noise_column. Nothing is estimated or profiled.

_DATA = os.path.join(REPO_ROOT, "data", "SalazarCavazos_MBoC2020.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for: the measurement columns of its rows that are not blank."""
    df = pd.read_csv(_DATA)
    df = df[df["condition"] == label].drop(columns=["condition", "time"])
    return tuple(c for c in df.columns if not c.startswith("sigma_") and df[c].notna().any())


def no_optimization(replicate):
    return {}


def Salazar_loss_config(replicate):
    """PEtab's observables (rules of the model, percent), normal noise with the sigma given on each measurement."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "noise_column":      f"sigma_{name}",
    } for name in measured(label)]}
