import functools
import math
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# The experiment: the cell rests without insulin (PEtab's pre-equilibration condition Dose_0), then insulin is switched on by events (Events.py) and the phosphorylations are followed for up to
# 30 minutes. Two simulation blocks and the events stand for PEtab's "preequilibration -> simulation condition".
#
# Pre-equilibration: untracked, only the state it leaves matters. The resting cell's slowest process is the receptor's basal uptake (k1aBasic: 4e-4 per minute at PEtab's optimum, 1e-6 at the lower
# bound); 1e6 minutes is enough for all of them (tests/test_brannmark.py: the state agrees with the reference's steady state to 2e-8 at k1aBasic = 1e-6 as well).
T_PREEQUIL = 1e6

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Brannmark's four sigmas are estimated and have no floor.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Brannmark_JBC2010.csv")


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
    return tuple(sorted(set(df.loc[df["condition"] == label, "time"])))


def solver_settings_Brannmark(replicate):
    """Pre-equilibrate, then simulate to this condition's last measurement on a grid that holds every measurement time (multiples of 0.01 minute)."""
    t_end = max(_times(replicate["Label"]))
    ticks = sorted({int(round(t * 100)) for t in _times(replicate["Label"])} | {0})
    g = math.gcd(*[u for u in ticks if u > 0])            # the coarsest grid (in hundredths of a minute) that holds all of them
    steps = ticks[-1] // g
    return make_solver_settings({
        'preequil': {'start': 0, 'end': T_PREEQUIL, 'n_points': 2, 'tracked': False},
        'observe': {'start': T_PREEQUIL, 'end': T_PREEQUIL + t_end, 'n_points': steps + 1},
    })
