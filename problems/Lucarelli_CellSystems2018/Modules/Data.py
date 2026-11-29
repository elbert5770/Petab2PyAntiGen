import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab condition: the TGF-beta dose and what SMAD2, 3 and 4 start at (a number, or the fitted total: the S<n>_from_total flags)."""
    return pd.read_csv(os.path.join(DATA, "Lucarelli_CellSystems2018_conditions.csv"))


def load_Lucarelli_data(replicate, data_path):
    """This condition's measurements, one column per observable it measured: a row per time and per replicate (the same observable at the same time
    more than once goes in further rows). A gene's value is the log10 of its measurement, as PEtab's observable is."""
    df = pd.read_csv(os.path.join(data_path, "Lucarelli_CellSystems2018.csv"))
    df = df[df["condition"] == replicate["Label"]].copy()
    df["_rep"] = df.groupby(["observable", "time"]).cumcount()
    wide = df.pivot_table(index=["time", "_rep"], columns="observable", values="measurement", aggfunc="first").reset_index().drop(columns="_rep")
    wide.columns.name = None
    return {replicate["Label"]: wide.sort_values("time", kind="stable").reset_index(drop=True)}
