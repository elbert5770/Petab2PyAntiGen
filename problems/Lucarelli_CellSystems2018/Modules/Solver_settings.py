import functools
import math
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Lucarelli declares no floors.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Lucarelli_CellSystems2018.csv")
_UNIT = 30                        # every measurement time is a multiple of this (minutes: 0, 30, 60, 90, 120, 180, 240, 360, 600)


def make_solver_settings(blocks, abs_tol=1e-10, rel_tol=1e-10, max_steps=200000):
    """Factory for solver settings dicts."""
    return {
        'integrator': 'cvode',
        'absolute_tolerance': abs_tol,
        'relative_tolerance': rel_tol,
        'maximum_num_steps': max_steps,
        'stiff': True,
        'variable_step_size': True,
        'simulation_blocks': blocks,
    }


@functools.lru_cache(maxsize=None)
def _times(label):
    df = pd.read_csv(_DATA, usecols=["condition", "time"])
    return tuple(df.loc[df["condition"] == label, "time"].to_numpy())


def solver_settings_Lucarelli(replicate):
    """Simulate to this condition's last measurement on a grid that holds every measurement time (about 100 points); a condition measured at t = 0 only, to 30 min."""
    units = sorted({round(t / _UNIT) for t in _times(replicate["Label"])} | {0})
    if units[-1] == 0:                                           # a condition measured only at t = 0 is simulated for one more step
        units.append(1)
    t_end = units[-1]
    g = math.gcd(*[u for u in units if u > 0])                  # the coarsest grid that holds all of them
    steps = math.ceil(100 / (t_end // g)) * (t_end // g)         # subdivide to get at least 100 intervals
    return make_solver_settings({'observe': {'start': 0, 'end': t_end * _UNIT, 'n_points': steps + 1}})
