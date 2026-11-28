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
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Perelson declares no floors.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Perelson_Science1996.csv")
_UNIT = 0.001                     # every measurement time (days) is a multiple of this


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
def _units():
    return sorted({round(t / _UNIT) for t in pd.read_csv(_DATA)["time"]} | {0})


def solver_settings_Perelson(replicate):
    """Simulate to the last measurement (7 days) on a grid that holds every measurement time: the times are not regular (0.105, 0.169, 0.282 ...),
    so the grid is their greatest common step."""
    units = _units()
    g = math.gcd(*[u for u in units if u > 0])
    return make_solver_settings({'observe': {'start': 0, 'end': units[-1] * _UNIT, 'n_points': units[-1] // g + 1}})
