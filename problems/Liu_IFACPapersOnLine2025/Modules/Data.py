import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the virus the tumour starts with (u_2)."""
    return pd.read_csv(os.path.join(DATA, "Liu_IFACPapersOnLine2025_conditions.csv"))


def load_Liu_data(replicate, data_path):
    """This condition's measured tumour cell numbers: one row per time and replicate (ten per time)."""
    df = pd.read_csv(os.path.join(data_path, "Liu_IFACPapersOnLine2025.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition")
    return {replicate["Label"]: df.reset_index(drop=True)}
