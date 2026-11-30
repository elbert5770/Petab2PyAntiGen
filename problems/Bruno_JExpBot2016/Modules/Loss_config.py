import functools
import os

import pandas as pd

from antimony_modules.Metabolism.carotenoid_cleavage_Bruno_JExpBot2016 import observable_ids
from AntiGen_paths import REPO_ROOT

# PEtab's noise is a number in each row of measurements.tsv (0.41, 0.11, ...): a sigma declared for every measurement, in the data file next to it (sigma_<observable>), nothing estimated.


def no_optimization(replicate):
    return {}


@functools.lru_cache(maxsize=None)
def _measured(label):
    """The observables that have measurements in this condition (each condition feeds one substrate and measures some of the products, not all five)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "data", "Bruno_JExpBot2016.csv"))
    df = df[df["condition"] == label]
    return tuple(name for name in observable_ids() if df[name].notna().any())


def Bruno_loss_config(replicate):
    """PEtab's observables measured in this condition, with the sigma given on each measurement."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "noise_column":      f"sigma_{name}",
    } for name in _measured(replicate["Label"])]}
