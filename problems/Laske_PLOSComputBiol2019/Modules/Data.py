import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the virions outside the cell (V_ex) and the protein synthesis rate (k_syn_P)."""
    return pd.read_csv(os.path.join(DATA, "Laske_PLOSComputBiol2019_conditions.csv"))


def load_Laske_data(replicate, data_path):
    """This condition's measurements, one column per observable it measured (the others are blank): the log observables are stored as natural logarithms."""
    df = pd.read_csv(os.path.join(data_path, "Laske_PLOSComputBiol2019.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    return {replicate["Label"]: df.reset_index(drop=True)}
