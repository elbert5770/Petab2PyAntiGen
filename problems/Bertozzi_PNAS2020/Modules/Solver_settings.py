from AntiGen_paths import REPO_ROOT  # noqa: F401

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Bertozzi's two sigmas are estimated and have no floor.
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


def solver_settings_Bertozzi(replicate):
    """Simulate the ten days of the data, one output a day. The amounts are millions (the susceptible), so the absolute tolerance is relative to the infected (hundreds to thousands)."""
    return make_solver_settings({'observe': {'start': 0.0, 'end': 10.0, 'n_points': 11}}, abs_tol=1e-8, rel_tol=1e-10)
