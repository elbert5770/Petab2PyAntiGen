from antimony_modules.Histone.h4_acetylation_Blasi_CellSystems2016 import observable_ids

# PEtab's one noise parameter, sigma, is estimated and shared by every observable (normal noise on the log scale): one profiled sigma, "sigma_pool" on every observable of the loss element.


def no_optimization(replicate):
    return {}


def Blasi_loss_config(replicate):
    """PEtab's fifteen observables (log rules of the model) against the log of the measured fractions, one sigma for all."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "sigma_pool":        "sigma",
    } for name in observable_ids()]}
