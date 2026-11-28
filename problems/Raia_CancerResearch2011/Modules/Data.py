import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab simulation condition: the IL-13 dose (il13_level)."""
    return pd.read_csv(os.path.join(DATA, "Raia_CancerResearch2011_conditions.csv"))


def load_Raia_data(replicate, data_path):
    """This condition's measurements: one row per time (and replicate), a column per observable it measures (the others are blank)."""
    df = pd.read_csv(os.path.join(data_path, "Raia_CancerResearch2011.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    return {replicate["Label"]: df.reset_index(drop=True)}
