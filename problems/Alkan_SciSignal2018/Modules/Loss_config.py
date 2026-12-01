import functools
import os

import pandas as pd

from antimony_modules.Oncology.dna_damage_response_Alkan_SciSignal2018 import observable_ids
from AntiGen_paths import REPO_ROOT

# PEtab's noise is a number per observable (``noiseFormula = noiseParameter1_<observable>`` with a fixed, not estimated, parameter sd_*): a sigma declared for every measurement of the observable, nothing
# is profiled and nothing is fitted, so every sigma is known and Levenberg-Marquardt is a route.
SIGMA = {
    "CellsCasp_count": 0.1,
    "Cells_count": 0.1,
    "Wip1_mRNA_fold": 1.0,
    "p21_mRNA_fold": 1.0,
    "pATM_au": 0.0794328234724281,
    "pChk1_au": 0.1,
    "pChk2_au": 0.3162277660168379,
    "pDNAPK_au": 0.1995262314968879,
    "pp53_au": 0.1995262314968879,
    "tp21_au": 0.3162277660168379,
    "tp53_au": 0.1995262314968879,
    "yH2AX_au": 0.1258925411794167,
}

_DATA = os.path.join(REPO_ROOT, "data", "Alkan_SciSignal2018.csv")


@functools.lru_cache(maxsize=None)          # the engine asks for it twice per simulation per gradient: read the file once
def measured(label):
    """The observables a condition has data for."""
    df = pd.read_csv(_DATA)
    df = df[df["condition"] == label]
    return tuple(name for name in observable_ids() if df[name].notna().any())


def no_optimization(replicate):
    return {}


def Alkan_loss_config(replicate):
    """PEtab's observables of this condition, each with its declared sigma."""
    label = replicate["Label"]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     label,
        "sigma_method":      "fixed",
        "sigma_value":       SIGMA[name],
    } for name in measured(label)]}
