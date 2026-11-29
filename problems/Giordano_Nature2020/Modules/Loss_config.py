# PEtab estimates one noise parameter for each observable (sd_TotalCases, ...), shared by every measurement of that observable: seven profiled sigmas, one block each
# (the observable entries of the one simulation).
from antimony_modules.Epidemic.sidarthe_Giordano_Nature2020 import observable_ids


def no_optimization(replicate):
    return {}


def Giordano_loss_config(replicate):
    """PEtab's seven observables, each with its own estimated sigma."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    } for name in observable_ids()]}
