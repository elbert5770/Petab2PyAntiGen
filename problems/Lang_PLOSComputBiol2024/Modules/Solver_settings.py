import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Lang declares no floors.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Lang_PLOSComputBiol2024.csv")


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
def _times():
    return tuple(float(t) for t in pd.read_csv(_DATA, usecols=["time"])["time"])


def solver_settings_Lang(replicate):
    """The 600 measurement times (seconds, not on a regular grid: the frames of a movie) are the output times; an explicit grid needs fixed-step output."""
    times = list(_times())
    settings = make_solver_settings({'observe': {'start': times[0], 'end': times[-1], 'times': times}})       # the engine reads the times; start and end are what the rest of it looks for
    settings['variable_step_size'] = False
    return settings
