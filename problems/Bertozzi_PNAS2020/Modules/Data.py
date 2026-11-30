import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's two conditions (conditions.tsv), one per state: the population N_ (a number) and the initially infected I0_, the basic reproduction number R0_ and the recovery rate gamma_, each the
    NAME of an estimated parameter of the state (I0_CA, R0_CA, gamma_CA, ...), which the fit sets (Update_opt_parameters.py). Kept as text."""
    return pd.read_csv(os.path.join(DATA, "Bertozzi_PNAS2020_conditions.csv"), dtype=str)


def load_Bertozzi_data(replicate, data_path):
    """This state's daily counts of confirmed infected: one row per day, the column of its observable (y_I_CA or y_I_NY)."""
    df = pd.read_csv(os.path.join(data_path, "Bertozzi_PNAS2020.csv"))
    df = df[df["condition"] == replicate["Label"]].drop(columns="condition").dropna(axis=1, how="all")
    return {replicate["Label"]: df.reset_index(drop=True)}
