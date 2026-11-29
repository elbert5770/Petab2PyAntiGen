import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT
from .Solver_settings import T_PREEQUIL

DATA = os.path.join(REPO_ROOT, "data")


@functools.lru_cache(maxsize=None)
def load_conditions():
    """One row per PEtab condition that has a measurement (9,169): the cell line it is in and its drug and stimulus settings (``<species>=<value>``, constants of the model)."""
    return pd.read_csv(os.path.join(DATA, "Froehlich_CellSystems2018_conditions.csv"))


@functools.lru_cache(maxsize=None)
def load_celllines():
    """The gene expression levels (the 122 parameters ``r<N>_k_RPKM2protein``) of each of the 143 cell lines."""
    return pd.read_csv(os.path.join(DATA, "Froehlich_CellSystems2018_celllines.csv")).set_index("cellline")


@functools.lru_cache(maxsize=None)
def _measurements():
    return pd.read_csv(os.path.join(DATA, "Froehlich_CellSystems2018.csv")).set_index("condition")["measurement"]


def load_Froehlich_data(replicate, data_path):
    """The condition's one measurement, the relative proliferation at steady state, as the observable of its cell line, at the start of the observation block."""
    line = replicate["cellline"]
    return {replicate["Label"]: pd.DataFrame({"time": [T_PREEQUIL], f"proliferation_{line}": [float(_measurements()[replicate["Label"]])]})}
