import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Borghans' one sigma is estimated and has no floor.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Borghans_BiophysChem1997.csv")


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


def solver_settings_Borghans(replicate):
    """Simulate to the last measurement (about 9 time units), with output at the 111 measurement times (irregular: an explicit list). The oscillator is tolerance-sensitive: at the engine's default
    1e-10 the observable is 2e-6 (relative) off PEtab's reference, at rtol 1e-12 / atol 1e-14 5e-12."""
    times = [0.0] + sorted(set(pd.read_csv(_DATA)["time"].astype(float)))
    settings = make_solver_settings({'observe': {'start': 0.0, 'end': times[-1], 'times': times}}, abs_tol=1e-14, rel_tol=1e-12)
    settings['variable_step_size'] = False                # explicit output times
    return settings
