from AntiGen_paths import REPO_ROOT  # noqa: F401

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Blasi's one sigma is estimated and has no floor.
SIGMA_FLOOR = "auto"

# PEtab measures at time = inf: the steady state. The model is read at T_STEADY (data/Blasi_CellSystems2016.csv carries the same time; benchmarks/Blasi_CellSystems2016/make_data.py writes it).
# The relaxation is governed by the acetylation rates (a_basal 0.07 and up at PEtab's optimum) and the fixed deacetylation d = 1; 1e5 is thousands of time constants, and
# tests/test_blasi.py checks the state against the reference's steady state at the nominal point and at random parameters.
T_STEADY = 1e5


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


def solver_settings_Blasi(replicate):
    """Simulate from 0 to T_STEADY with output at the end (two points: the steady state is the only thing measured)."""
    return make_solver_settings({'observe': {'start': 0.0, 'end': T_STEADY, 'n_points': 2}})
