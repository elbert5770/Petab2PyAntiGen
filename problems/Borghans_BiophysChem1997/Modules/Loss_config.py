from antimony_modules.Calcium.ip3_calcium_oscillator_Borghans_BiophysChem1997 import observable_ids

# PEtab's one noise parameter, sigma, is estimated: one profiled sigma on the log10 scale of the observable (the engine's concentrated likelihood). No sigma_pool is needed.


def no_optimization(replicate):
    return {}


def Borghans_loss_config(replicate):
    """PEtab's observable Ca (log10 of offset + Z * scale, a rule of the model) against the log10 of the measurements."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    } for name in observable_ids()]}
