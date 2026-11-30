import os

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Every sigma is declared in the data file.
SIGMA_FLOOR = "auto"

T_END = 180.0                   # minutes: the last measurement (every time is a multiple of 5)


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


def solver_settings_Bruno(replicate):
    """Simulate the three hours of the data, one output every five minutes (every measurement time, 5 .. 180 min, is a multiple of 5)."""
    return make_solver_settings({'observe': {'start': 0, 'end': T_END, 'n_points': int(T_END / 5) + 1}})
