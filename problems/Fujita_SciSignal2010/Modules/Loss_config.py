from antimony_modules.Signaling.egf_akt_s6_Fujita_SciSignal2010 import observable_ids

# PEtab's noise is a number in each row of measurements.tsv (0.01, 0.02, ...): a sigma declared for every measurement, in the data file next to it (sigma_<observable>), nothing estimated.


def no_optimization(replicate):
    return {}


def Fujita_loss_config(replicate):
    """PEtab's three observables with the sigma given on each measurement."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "noise_column":      f"sigma_{name}",
    } for name in observable_ids()]}
