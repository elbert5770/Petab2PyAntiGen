import os

import pandas as pd


def load_Crauste_data(replicate, data_path):
    """The counts of four cell types at 8 days (not every type at every day): one row per day, a column per observable and a sigma_<observable> column beside it (PEtab's declared sigma of
    each point); blank where a type was not measured that day."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Crauste_CellSystems2017.csv"))}
