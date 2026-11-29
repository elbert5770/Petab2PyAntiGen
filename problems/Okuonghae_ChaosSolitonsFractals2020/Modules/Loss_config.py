# PEtab estimates one noise parameter for each observable (sd_Cumulative, sd_ActiveCases), each shared by every measurement of that observable: two profiled
# sigmas, one block each (the observable entries of the one simulation).
OBSERVABLES = ("observable_Cumulative", "observable_ActiveCases")


def no_optimization(replicate):
    return {}


def Okuonghae_loss_config(replicate):
    """The two observables, cumulative and active detected cases, each with its own estimated sigma."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    } for name in OBSERVABLES]}
