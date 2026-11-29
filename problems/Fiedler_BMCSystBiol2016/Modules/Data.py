import os

import pandas as pd

from AntiGen_paths import REPO_ROOT
from .Solver_settings import T_PREEQUIL

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the concentration of each inhibitor (sorafenib, UO126), held from the start."""
    return pd.read_csv(os.path.join(DATA, "Fiedler_BMCSystBiol2016_conditions.csv"))


def load_Fiedler_data(replicate, data_path):
    """This condition's measurements: one row per (time, replicate), one column per observable and gel (``pErk_20140430_gel1`` ...), blank = not measured.

    Simulation time starts at the pre-equilibration, so the measurement times are shifted by T_PREEQUIL."""
    df = pd.read_csv(os.path.join(data_path, "Fiedler_BMCSystBiol2016.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    df["time"] = df["time"] + T_PREEQUIL
    return {replicate["Label"]: df.reset_index(drop=True)}
