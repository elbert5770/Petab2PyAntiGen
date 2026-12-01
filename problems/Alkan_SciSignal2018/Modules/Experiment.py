"""Experiment registry: one 'replicate' entry per simulation."""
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
    for row in load_conditions().to_dict("records"):          # PEtab's 73 conditions: the three drug levels
        key = row["condition"]
        exp.replicates[key] = make_replicate({
            "Label":                 key,
            "Events":                generate_no_events,
            "Data":                  load_Alkan_data,
            "Observed_species":      all_observables,
            "Solver_settings":       solver_settings_Alkan,
            "Update_parameters":     update_Alkan,
            "Update_opt_parameters": update_opt_Alkan,
            "no_inputs":             True,                       # the three drug levels are constant from t = 0: a parameter of the condition, no event
        }, **row)
    return exp


EXPERIMENT_Alkan = _build_experiment()


def get_EXPERIMENTS():
    """Returns a dict mapping experiment name -> Experiment."""
    return {k: v for k, v in globals().items() if k.startswith('EXPERIMENT_')}


def get_EXPERIMENT(name):
    """Returns a single Experiment by name."""
    return globals().get(name)
