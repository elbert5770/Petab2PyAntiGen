# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
# AMICI: RoadRunner's CVODE cannot cross the 0.01 s ramp at which the Step* rules switch the ligand binding on (t = 1799.99 s) at a tight tolerance: it never returns. AMICI treats the
# breakpoints as events and integrates all four conditions in about a second. Run from WSL or Linux (python -m pyantigen.setup_env).
BACKEND = "amici"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Chen declares no floors.
SIGMA_FLOOR = "auto"

import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

_DATA = os.path.join(REPO_ROOT, "data", "Chen_MSB2009.csv")


def make_solver_settings(blocks, abs_tol=1e-12, rel_tol=1e-8, max_steps=2000000):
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


def solver_settings_Chen(replicate):
    """Simulate from 0 (the cells settle for 1800 s, then the ligand acts) to the last measurement, with output at the ten measurement times."""
    times = [0.0] + sorted(set(pd.read_csv(_DATA)["time"].astype(float)))
    settings = make_solver_settings({'observe': {'start': 0.0, 'end': times[-1], 'times': times}})
    settings['variable_step_size'] = False                # explicit output times
    return settings
