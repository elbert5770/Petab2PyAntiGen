from antimony_modules.Signaling.jak_stat5_Boehm_JProteomeRes2014 import observable_ids

# PEtab estimates three noise parameters, sd_pSTAT5A_rel, sd_pSTAT5B_rel and sd_rSTAT5A_rel, one for each observable: three profiled sigmas (the engine's concentrated likelihood), one per block.


def no_optimization(replicate):
    return {}


def Boehm_loss_config(replicate):
    """PEtab's three observables (rules of the model) against the measured percentages."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    } for name in observable_ids()]}
