import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's 73 conditions (conditions.tsv): the levels of doxorubicin, gemcitabine and SN-38 (numbers, not names)."""
    return pd.read_csv(os.path.join(DATA, "Alkan_SciSignal2018_conditions.csv"))


def load_Alkan_data(replicate, data_path):
    """This condition's measurements, one row per replicate and time (hours), a column per observable (blank where the observable was not measured)."""
    df = pd.read_csv(os.path.join(data_path, "Alkan_SciSignal2018.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
