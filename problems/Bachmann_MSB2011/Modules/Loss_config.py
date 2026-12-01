import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# PEtab's noise (all on the log10 scale of the readouts except pSTAT5B_rel): ten noise parameters are shared by the series of an observable group and are profiled out, one sigma over every condition
# (the observables of a group carry the same "sigma_pool" and every loss element the same "sigma_block", Optimizer_settings.py). The STAT5 blots (pSTAT5_au, tSTAT5_au) share sd_STAT5_au, and in
# the SOCS3 over-expression condition pSTAT5_au adds sd_pSTAT5_socs3oe to it: sums of fitted parameters, so these series use the model's own rule noise_<series> as their sigma
# (``noise_variable``) and the two parameters are fitted with the rest.
POOLS = [("observable_CISRNA_fold", "sd_RNA_fold"), ("observable_SOCS3RNA_fold", "sd_RNA_fold"), ("observable_CIS_abs", "sd_CIS_abs"), ("observable_CIS_au", "sd_CIS_au"),
         ("observable_SHP1_abs", "sd_SHP1_abs"), ("observable_tSHP1_au", "sd_SHP1_au"), ("observable_SOCS3_abs", "sd_SOCS3_abs"), ("observable_SOCS3_au", "sd_SOCS3_au"),
         ("observable_STAT5_abs", "sd_STAT5_abs"), ("observable_pEpoR_au", "sd_JAK2EpoR_au"), ("observable_pJAK2_au", "sd_JAK2EpoR_au"), ("observable_pSTAT5B_rel", "sd_pSTAT5_rel")]
DECLARED = ("observable_pSTAT5_au", "observable_tSTAT5_au")

_DATA = os.path.join(REPO_ROOT, "data", "Bachmann_MSB2011.csv")


def pool_of(name):
    """The profiled noise parameter an observable series shares with the others of its group, or None for the series whose noise is the model's rule."""
    if name.startswith(DECLARED):
        return None
    return next(sd for prefix, sd in POOLS if name.startswith(prefix))


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The series a condition has data for."""
    df = pd.read_csv(_DATA, usecols=["condition", "observable"])
    return tuple(dict.fromkeys(df.loc[df["condition"] == label, "observable"]))


def no_optimization(replicate):
    return {}


def Bachmann_loss_config(replicate):
    """The readout series this condition has data for, each with the noise parameter of its observable (profiled) or the model's noise rule."""
    label = replicate["Label"]
    entries = []
    for name in measured(label):
        entry = {"observed_variable": name, "data_column": name, "time_column": "time", "data_dict_key": label}
        pool = pool_of(name)
        entry.update({"sigma_pool": pool} if pool else {"noise_variable": f"noise_{name}"})
        entries.append(entry)
    return {"observables": entries}
