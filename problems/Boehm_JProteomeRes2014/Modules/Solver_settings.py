import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Boehm's three sigmas are estimated and have no floor.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Boehm_JProteomeRes2014.csv")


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


def solver_settings_Boehm(replicate):
    """Simulate to the last measurement (240 minutes), with output at the 16 measurement times (irregular: an explicit list)."""
    times = sorted(set(pd.read_csv(_DATA)["time"].astype(float)))
    settings = make_solver_settings({'observe': {'start': times[0], 'end': times[-1], 'times': times}})
    settings['variable_step_size'] = False                # explicit output times
    return settings
