import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's 19 conditions (conditions.tsv): a strain (wt, T1, T3, T5) in an experiment. Each of Bacmax, beta, kdegi, kdim, ksyn and tau is the NAME of the estimated parameter the condition uses
    (Bacmax_typeIDT1_ExpID1, kdim_typeIDT1, ...), which the fit sets (Update_opt_parameters.py). Kept as text."""
    return pd.read_csv(os.path.join(DATA, "Beer_MolBioSystems2014_conditions.csv"), dtype=str)


def load_Beer_data(replicate, data_path):
    """This condition's measurements: 714 times (every 5 minutes, 0 to 3565), the culture (Bacnorm) and the reporter (IndconcNormRange)."""
    df = pd.read_csv(os.path.join(data_path, "Beer_MolBioSystems2014.csv"))
    return {replicate["Label"]: df[df["condition"] == replicate["Label"]].drop(columns="condition").reset_index(drop=True)}
