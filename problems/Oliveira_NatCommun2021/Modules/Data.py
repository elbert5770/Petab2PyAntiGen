import os

import pandas as pd


def load_Oliveira_data(replicate, data_path):
    """The daily cumulative deaths and symptomatic cases, one row per day."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Oliveira_NatCommun2021.csv"))}
