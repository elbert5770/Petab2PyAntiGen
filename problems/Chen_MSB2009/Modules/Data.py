import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the EGF (c1) and heregulin (c514) concentration it holds from t = 1800 s on (the Step* rules of the model switch the ligand binding on then)."""
    return pd.read_csv(os.path.join(DATA, "Chen_MSB2009_conditions.csv"))


def load_Chen_data(replicate, data_path):
    """This condition's measurements: ten times, a column per observable and a sigma_<observable> column beside it (PEtab's declared sigma of each point)."""
    df = pd.read_csv(os.path.join(data_path, "Chen_MSB2009.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
