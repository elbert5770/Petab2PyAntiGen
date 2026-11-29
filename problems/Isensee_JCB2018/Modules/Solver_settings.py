import functools
import math
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# The experiment: the neurons rest (PEtab's pre-equilibration condition model1_data49 has every input off), then the medium changes: forskolin, IBMX, H89 and the cAMP
# analogues are switched on by events (Events.py), and the signals are followed for up to 180 min. Two simulation blocks and the events stand for PEtab's
# "preequilibration -> simulation condition".
#
# Pre-equilibration: untracked, only the state it leaves matters. T_PREEQUIL is long enough for the slowest process of the resting cell to have settled (see
# tests/test_isensee.py: the state agrees with the reference's steady state at the nominal and at random parameters).
T_PREEQUIL = 1e5

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Every sigma comes from the model's rules here.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Isensee_JCB2018.csv")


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


def solver_settings_Isensee(replicate):
    """Pre-equilibrate, then simulate to this condition's last measurement on a grid of about 100 points that holds every measurement time (a condition measured
    only at t = 0 is simulated for a minute)."""
    units = sorted({int(round(t)) for t in _times(replicate["Label"])} | {0})
    if units[-1] == 0:
        units.append(1)
    t_end = units[-1]
    g = math.gcd(*[u for u in units if u > 0])                  # the coarsest grid that holds all of them
    steps = math.ceil(100 / (t_end // g)) * (t_end // g)         # subdivide to get at least 100 intervals
    return make_solver_settings({
        'preequil': {'start': 0, 'end': T_PREEQUIL, 'n_points': 2, 'tracked': False},
        'observe': {'start': T_PREEQUIL, 'end': T_PREEQUIL + t_end, 'n_points': steps + 1},
    })
