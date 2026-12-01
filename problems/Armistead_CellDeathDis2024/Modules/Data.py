import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's 2 conditions (conditions.tsv): wild type (S_on = 1) and the Hai1a deletion mutant (S_on = 0), each with its own measured starting concentrations. Numbers, not names."""
    return pd.read_csv(os.path.join(DATA, "Armistead_CellDeathDis2024_conditions.csv"))


def load_Armistead_data(replicate, data_path):
    """This condition's measurements, one row per replicate and time (0 and 2 days), a column per observable (blank where the observable was not measured)."""
    df = pd.read_csv(os.path.join(data_path, "Armistead_CellDeathDis2024.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
