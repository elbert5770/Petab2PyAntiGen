# The experiment: PEtab measures the steady state of every condition (time = inf). Here the network is integrated for T_PREEQUIL time units with nothing recorded (an untracked block, as
# for the other pre-equilibrated problems) and observed at the start of the next one. At PEtab's nominal parameters RoadRunner's rates of change are 1.7e-9 of the states' at 1e4 and
# 7e-13 at 1e5 (tests/test_froehlich.py checks the observable against the steady state).
T_PREEQUIL = 1e5

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Every sigma is declared (1).
SIGMA_FLOOR = "auto"


def make_solver_settings(blocks, abs_tol=1e-10, rel_tol=1e-8, max_steps=2000000):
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


def solver_settings_Froehlich(replicate):
    """Pre-equilibrate, then observe at the start of the next block."""
    return make_solver_settings({
        'preequil': {'start': 0, 'end': T_PREEQUIL, 'n_points': 2, 'tracked': False},
        'observe': {'start': T_PREEQUIL, 'end': T_PREEQUIL + 1, 'n_points': 2},
    })
