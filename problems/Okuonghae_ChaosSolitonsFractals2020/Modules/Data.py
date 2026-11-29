import os

import pandas as pd


def load_Okuonghae_data(replicate, data_path):
    """The daily active and cumulative detected cases, one row per day (days 4 and 11 were not measured)."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Okuonghae_ChaosSolitonsFractals2020.csv"))}
