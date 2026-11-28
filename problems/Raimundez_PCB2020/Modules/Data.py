import os

import pandas as pd

from AntiGen_paths import REPO_ROOT
from .Solver_settings import T_PREEQUIL

DATA = os.path.join(REPO_ROOT, "data")


def load_conditions():
    """One row per PEtab simulation condition: the inputs it switches on (EGF and cetuximab levels) and the cell line and medium it is in."""
    return pd.read_csv(os.path.join(DATA, "Raimundez_PCB2020_conditions.csv"))


def load_Raimundez_data(replicate, data_path):
    """This condition's measurements, from the long file (condition, time, observable, measurement, sigma) to one row per time with a column per
    observable it was measured in and a sigma_<observable> column beside it (the engine's per-point sigma).

    Simulation time starts at the pre-equilibration, so the measurement times are shifted by T_PREEQUIL."""
    df = pd.read_csv(os.path.join(data_path, "Raimundez_PCB2020.csv"))
    df = df[df["condition"] == replicate["Label"]]
    wide = df.pivot(index="time", columns="observable", values="measurement")
    sigma = df.pivot(index="time", columns="observable", values="sigma").add_prefix("sigma_")
    wide = pd.concat([wide, sigma], axis=1).reset_index()
    wide.columns.name = None
    wide["time"] = wide["time"] + T_PREEQUIL
    return {replicate["Label"]: wide}
