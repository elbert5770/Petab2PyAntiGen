import os

import pandas as pd


def load_Perelson_data(replicate, data_path):
    """log10 of the HIV-RNA copies per ml, one row per time (PEtab's observable is log10-transformed: the data are stored on that scale)."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Perelson_Science1996.csv"))}
