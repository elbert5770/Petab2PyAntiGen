import os

import pandas as pd

from AntiGen_paths import REPO_ROOT
from .Solver_settings import T_PREEQUIL

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab simulation condition: the level of each input the medium switches on, and when (minutes after the start of the condition)."""
    return pd.read_csv(os.path.join(DATA, "Isensee_JCB2018_conditions.csv"))


def load_Isensee_data(replicate, data_path):
    """This condition's measurements: one row per (time, replicate), one column per observable, blank = not measured (each condition measures one).

    Simulation time starts at the pre-equilibration, so the measurement times are shifted by T_PREEQUIL."""
    df = pd.read_csv(os.path.join(data_path, "Isensee_JCB2018.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    df["time"] = df["time"] + T_PREEQUIL
    return {replicate["Label"]: df.reset_index(drop=True)}
