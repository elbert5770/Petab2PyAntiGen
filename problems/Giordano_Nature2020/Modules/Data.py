import os

import pandas as pd


def load_Giordano_data(replicate, data_path):
    """The daily counts of Italy's first 45 days: the seven observables, one row per day (the last three start on day 3)."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Giordano_Nature2020.csv"))}
