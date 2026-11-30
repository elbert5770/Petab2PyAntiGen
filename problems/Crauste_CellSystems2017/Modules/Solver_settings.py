# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Crauste declares no floors.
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


def solver_settings_Crauste(replicate):
    """Simulate the 28 days of the data, one output a day (every measurement time is a whole day)."""
    # The pathogen collapses between day 8 and 13 and the counts there depend on the tolerance (EarlyEffector at day 13: 5278 at 1e-6, 6485.9 at 1e-10, 6488.7 at 1e-13, the benchmark's
    # own value 6488.5): integrate to 1e-13, as PEtab's reference does.
    return make_solver_settings({'observe': {'start': 0, 'end': 28, 'n_points': 29}}, abs_tol=1e-16, rel_tol=1e-13)
