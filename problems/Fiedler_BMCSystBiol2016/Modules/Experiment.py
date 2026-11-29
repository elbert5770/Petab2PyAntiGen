"""Experiment registry: one 'replicate' entry per PEtab simulation condition."""
from .Data import *
from .Events import *
from .Loss_config import *
from .Observed_species import *
from .Solver_settings import *
from .Update_parameters import *
from .Update_opt_parameters import *

from dataclasses import dataclass, field


@dataclass
class Experiment:
    # Which replicates are fitted together, and how their losses are weighted, is a property of the optimization:
    # Optimization.groups in Optimizer_settings.py. The experiment only says what can be simulated.
    replicates: dict = field(default_factory=dict)


def make_replicate(config, **meta):
    """Build one replicate entry from a config dict (see PyAntiGen's template Experiment.py)."""
    return {**dict(config), **meta}


def _build_experiment():
    exp = Experiment()
    for row in load_conditions().to_dict("records"):          # 3 PEtab conditions
        key = row["condition"]
        on = bool(switches(row))
        exp.replicates[key] = make_replicate({
            "Label":                 key,
            "Events":                Fiedler_events if on else generate_no_events,
            "Data":                  load_Fiedler_data,
            "Observed_species":      all_observables,
            "Solver_settings":       solver_settings_Fiedler,
            "Update_parameters":     update_Fiedler,
            "Update_opt_parameters": update_opt_no_parameters,
            **({} if on else {"no_inputs": True}),               # the control has no event: nothing for AMICI to schedule (k1max's clock is a rule of time in the model itself)
        }, **row)
    return exp


EXPERIMENT_Fiedler = _build_experiment()


def get_EXPERIMENTS():
    """Returns a dict mapping experiment name -> Experiment."""
    return {k: v for k, v in globals().items() if k.startswith('EXPERIMENT_')}


def get_EXPERIMENT(name):
    """Returns a single Experiment by name."""
    return globals().get(name)
