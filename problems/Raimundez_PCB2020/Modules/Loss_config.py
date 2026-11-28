import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise is a number in each row of measurements.tsv (noiseParameters = 0.10, 0.04, ...): a declared sigma per point, in the data file next
# to the measurement (its sigma column, which Data.py turns into sigma_<observable>) and named as the observable's noise_column. Nothing is
# estimated or profiled.

_DATA = os.path.join(REPO_ROOT, "data", "Raimundez_PCB2020.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for."""
    df = pd.read_csv(_DATA, usecols=["condition", "observable"])
    return tuple(sorted(df.loc[df["condition"] == label, "observable"].unique()))


def no_optimization(replicate):
    return {}


def Raimundez_loss_config(replicate):
    """PEtab's observables (rules of the model: a fitted scale times a signal), normal noise with the sigma given on each measurement."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "noise_column":      f"sigma_{name}",
    } for name in measured(label)]}
