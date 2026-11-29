import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the wild type."""
    return pd.read_csv(os.path.join(DATA, "Lang_PLOSComputBiol2024_conditions.csv"))


def load_Lang_data(replicate, data_path):
    """The 600 times of the 16 observables (median fluorescence of eight proteins in the nucleus and in the cytoplasm), one column each."""
    df = pd.read_csv(os.path.join(data_path, "Lang_PLOSComputBiol2024.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition")
    return {replicate["Label"]: df.reset_index(drop=True)}
