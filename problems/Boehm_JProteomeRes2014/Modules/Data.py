import os

import pandas as pd


def load_Boehm_data(replicate, data_path):
    """The 48 measurements: 16 times (minutes), a column per observable (percentages of phosphorylated STAT5A, phosphorylated STAT5B and total STAT5A); the three share their times."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Boehm_JProteomeRes2014.csv"))}
