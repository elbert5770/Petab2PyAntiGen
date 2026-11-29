import os

import pandas as pd


def load_Elowitz_data(replicate, data_path):
    """The fluorescence at 58 times, as log10 (PEtab's observable is log10-transformed): one row per time."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Elowitz_Nature2000.csv"))}
