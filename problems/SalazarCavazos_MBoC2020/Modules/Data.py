import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab simulation condition: the EGF concentration (M) of the medium."""
    return pd.read_csv(os.path.join(DATA, "SalazarCavazos_MBoC2020_conditions.csv"))


def load_Salazar_data(replicate, data_path):
    """This condition's measurements: one row per time, a column per observable and its sigma (the others are blank)."""
    df = pd.read_csv(os.path.join(data_path, "SalazarCavazos_MBoC2020.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    return {replicate["Label"]: df.reset_index(drop=True)}
