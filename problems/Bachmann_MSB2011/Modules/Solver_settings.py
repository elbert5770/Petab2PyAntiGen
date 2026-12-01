import functools
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Bachmann's ten profiled sigmas are estimated and have no floor.
SIGMA_FLOOR = "auto"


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


_DATA = os.path.join(REPO_ROOT, "data", "Bachmann_MSB2011.csv")


@functools.lru_cache(maxsize=None)
def _times(label):
    df = pd.read_csv(_DATA, usecols=["condition", "time"])
    return tuple(sorted(set(df.loc[df["condition"] == label, "time"].astype(float))))


def solver_settings_Bachmann(replicate):
    """Simulate from 0 to this condition's last measurement (minutes), with output at its measurement times (an explicit list; 0 is added: a condition measured at one time only needs two)."""
    times = sorted(set(_times(replicate["Label"])) | {0.0})
    settings = make_solver_settings({'observe': {'start': 0.0, 'end': times[-1], 'times': times}}, abs_tol=1e-14, rel_tol=1e-12)
    settings['variable_step_size'] = False                # explicit output times
    return settings
