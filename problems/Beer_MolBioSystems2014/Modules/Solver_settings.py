from AntiGen_paths import REPO_ROOT  # noqa: F401

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Beer's two sigmas are estimated and have no floor.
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


def solver_settings_Beer(replicate):
    """Simulate the 3565 minutes of the data with output every 5 minutes (714 times, every measurement time is one of them)."""
    return make_solver_settings({'observe': {'start': 0.0, 'end': 3565.0, 'n_points': 714}})
