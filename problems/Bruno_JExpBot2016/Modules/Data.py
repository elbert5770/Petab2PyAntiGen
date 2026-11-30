import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's six conditions (conditions.tsv): per condition, what each of the initial amounts (init_<species>) and the rate multipliers (k..._multiplier) is: a number, or the NAME of an estimated
    parameter (init_b10_1, szea, ...), which the fit sets (Update_opt_parameters.py). Kept as text."""
    return pd.read_csv(os.path.join(DATA, "Bruno_JExpBot2016_conditions.csv"), dtype=str)


def load_Bruno_data(replicate, data_path):
    """This condition's measurements: one row per time, a column per observable and a sigma_<observable> column beside it (PEtab's declared sigma of each point); blank where an observable
    was not measured in the condition."""
    df = pd.read_csv(os.path.join(data_path, "Bruno_JExpBot2016.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
