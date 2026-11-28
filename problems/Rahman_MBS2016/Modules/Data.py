import os

import pandas as pd


def load_Rahman_data(replicate, data_path):
    """The yearly prevalence (percent of the population with the disease), one row per time."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Rahman_MBS2016.csv"))}
