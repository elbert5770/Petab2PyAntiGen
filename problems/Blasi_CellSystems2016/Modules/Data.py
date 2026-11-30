import os

import pandas as pd


def load_Blasi_data(replicate, data_path):
    """The steady-state measurements: 18 rows (the replicates, all at the time the model is read at), a column per observable holding the natural log of the fraction of an H4 state; blank in the
    last six rows of the three observables that have 12 replicates."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Blasi_CellSystems2016.csv"))}
