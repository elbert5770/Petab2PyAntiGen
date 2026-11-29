import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Okuonghae declares no floors.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Okuonghae_ChaosSolitonsFractals2020.csv")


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


def solver_settings_Okuonghae(replicate):
    """Simulate the 47 days of the data, one output per day (the data are daily: every measurement time is a whole day)."""
    t_end = int(pd.read_csv(_DATA)["time"].max())
    return make_solver_settings({'observe': {'start': 0, 'end': t_end, 'n_points': t_end + 1}})
