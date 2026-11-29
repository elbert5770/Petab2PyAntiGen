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
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Laske declares no floors.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Laske_PLOSComputBiol2019.csv")
_UNIT = 0.25                      # every measurement time (hours) is a multiple of this: 0.25 .. 2 (nuclear fractions), 1 .. 10, 20, 24, 28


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


def solver_settings_Laske(replicate):
    """Simulate to this condition's last measurement on a grid that holds every measurement time (at least 100 intervals)."""
    units = sorted({round(t / _UNIT) for t in _times(replicate["Label"])} | {0})
    t_end = units[-1]
    g = math.gcd(*[u for u in units if u > 0])                  # the coarsest grid that holds all of them
    steps = math.ceil(100 / (t_end // g)) * (t_end // g)         # subdivide to get at least 100 intervals
    return make_solver_settings({'observe': {'start': 0, 'end': t_end * _UNIT, 'n_points': steps + 1}})
