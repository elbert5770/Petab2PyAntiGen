# The experiment: the cells rest (the cascade without inhibitors is at its steady state, which PEtab's SBML writes as closed-form initial assignments), then the inhibitor of the condition
# is switched on by an event (Events.py) and the clock of k1max starts (the model's parameter t_start is T_PREEQUIL: keep the two equal; tests/test_fiedler.py checks it). Two blocks and the
# event stand for PEtab's one simulation from t = 0. The pre-equilibration is untracked; it reaches the SBML's initial state to 1e-15 within 100 hours.
T_PREEQUIL = 10000.0

# Solver backend: "roadrunner", "amici" or "auto" (the stage default).  Overridden by
# `Model_run.py --backend` and by the PYANTIGEN_BACKEND environment variable.
BACKEND = "auto"
# Where AMICI keeps compiled models.  None: PYANTIGEN_AMICI_CACHE, else ~/.cache/pyantigen/amici_models.
AMICI_CACHE_DIR = None
# How a data-floored block gets its sigma ("auto" picks "fixed" for AMICI multistart/profile/FIM). Every sigma comes from the model's rules here.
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


def solver_settings_Fiedler(replicate):
    """Pre-equilibrate, then simulate the 10 hours of the data on a grid of a quarter hour (every measurement time, 0 .. 10 h, is a multiple of it)."""
    return make_solver_settings({
        'preequil': {'start': 0, 'end': T_PREEQUIL, 'n_points': 2, 'tracked': False},
        'observe': {'start': T_PREEQUIL, 'end': T_PREEQUIL + 10.0, 'n_points': 41},
    })
