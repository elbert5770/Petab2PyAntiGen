import functools
import math
import os

import pandas as pd

from AntiGen_paths import REPO_ROOT

# The experiment: the cells are pre-equilibrated with every input off (PEtab's pre-equilibration conditions model1_data1 ... 4: one per cell line
# and medium), then EGF and/or cetuximab are switched on by an event (Events.py), and the signals are followed for up to 72 h. Two simulation
# blocks and the event stand for PEtab's "preequilibration -> simulation condition".
#
# Pre-equilibration: the slowest process is the membrane turnover (kdeg_membran 2e-3 per min in MKN1, 1.2e-3 in HS746T: 500 to 800 min), so 1e5 min is
# more than 100 time constants at PEtab's parameters, and the state it leaves agrees with the reference's steady state. It is untracked: only the
# state it leaves matters.
T_PREEQUIL = 1e5

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Every sigma is declared here.
SIGMA_FLOOR = "auto"

_DATA = os.path.join(REPO_ROOT, "data", "Raimundez_PCB2020.csv")
_UNIT = 0.5                       # every measurement time is a multiple of this (minutes: 7.5, 15, 240, 4320 ...)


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


def solver_settings_Raimundez(replicate):
    """Pre-equilibrate, then simulate to this condition's last measurement on a grid that holds every measurement time (about 100 points).
    A condition measured only at t = 0 is simulated for one minute."""
    units = sorted({round(t / _UNIT) for t in _times(replicate["Label"])} | {0})
    if units[-1] == 0:
        units.append(round(1 / _UNIT))
    t_end = units[-1]
    g = math.gcd(*[u for u in units if u > 0])                  # the coarsest grid that holds all of them
    steps = math.ceil(100 / (t_end // g)) * (t_end // g)         # subdivide to get at least 100 intervals
    return make_solver_settings({
        'preequil': {'start': 0, 'end': T_PREEQUIL, 'n_points': 2, 'tracked': False},
        'observe': {'start': T_PREEQUIL, 'end': T_PREEQUIL + t_end * _UNIT, 'n_points': steps + 1},
    })
