# PEtab's noise: sigma = noiseParameter1 + noiseParameter2_<protein>_<nuc|cyt> * y, all 17 estimated. It is the model's own rule noise_<observable> (the module), read at every
# data time as the sigma of that point: ``noise_variable``; the noise parameters are fitted like any other parameter.
from .Observed_species import OBSERVABLES


def no_optimization(replicate):
    return {}


def Lang_loss_config(replicate):
    """PEtab's 16 observables, each with the sigma its own rule gives."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "noise_variable":    f"noise_{name}",
    } for name in OBSERVABLES]}
