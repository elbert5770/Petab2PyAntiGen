import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """PEtab's 36 conditions (conditions.tsv): numbers, not names. Epo (the dose), ActD, CISoe and SOCS3oe (switches), and the multipliers of the initial CIS, SOCS3 and SHP1 and the initial
    receptor-bound CIS; Update_parameters.py sets them in the model."""
    return pd.read_csv(os.path.join(DATA, "Bachmann_MSB2011_conditions.csv"))


def load_Bachmann_data(replicate, data_path):
    """This condition's measurements from the long file (condition, time, observable series, measurement): one row per time (and per replicate of that time), a column per series. The measurements of a
    log10 observable are stored as their log10."""
    df = pd.read_csv(os.path.join(data_path, "Bachmann_MSB2011.csv"))
    df = df[df["condition"] == replicate["Label"]].copy()
    df["k"] = df.groupby(["observable", "time"]).cumcount()                   # a measurement repeated at a time is a row of its own
    wide = df.pivot(index=["time", "k"], columns="observable", values="measurement").reset_index().sort_values(["time", "k"]).drop(columns="k")
    wide.columns.name = None
    return {replicate["Label"]: wide.reset_index(drop=True)}
