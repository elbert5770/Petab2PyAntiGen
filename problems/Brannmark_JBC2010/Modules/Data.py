import os

import pandas as pd

from AntiGen_paths import REPO_ROOT
from .Solver_settings import T_PREEQUIL

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's eight conditions (conditions.tsv): the dose and the time of each of two insulin steps (nM, minutes after the start of the condition)."""
    return pd.read_csv(os.path.join(DATA, "Brannmark_JBC2010_conditions.csv"))


def load_Brannmark_data(replicate, data_path):
    """This condition's measurements: one row per time, a column per data series (an observable with its own scale); blank where the series was not measured at that time.

    Simulation time starts at the pre-equilibration, so the measurement times are shifted by T_PREEQUIL."""
    df = pd.read_csv(os.path.join(data_path, "Brannmark_JBC2010.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    df["time"] = df["time"] + T_PREEQUIL
    return {replicate["Label"]: df.reset_index(drop=True)}
