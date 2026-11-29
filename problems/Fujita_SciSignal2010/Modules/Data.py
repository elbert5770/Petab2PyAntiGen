import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition that has measurements: the EGF concentration (ng/mL) it holds from t = 0 to the end (a step)."""
    return pd.read_csv(os.path.join(DATA, "Fujita_SciSignal2010_conditions.csv"))


def load_Fujita_data(replicate, data_path):
    """This condition's measurements: one row per time, a column per observable and a sigma_<observable> column beside it (PEtab's declared sigma of each point)."""
    df = pd.read_csv(os.path.join(data_path, "Fujita_SciSignal2010.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
