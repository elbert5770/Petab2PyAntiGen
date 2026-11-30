import os

import pandas as pd


def load_Borghans_data(replicate, data_path):
    """The 111 measurements of cytosolic calcium: one row per time, the column Ca holding the LOG10 of PEtab's measurement (the observable is log10-transformed, with normal noise on that
    scale)."""
    return {replicate["Label"]: pd.read_csv(os.path.join(data_path, "Borghans_BiophysChem1997.csv"))}
