from antimony_modules.GeneRegulation.bacterial_induction_Beer_MolBioSystems2014 import observable_ids

# PEtab estimates two noise parameters, sd_Bacnorm and sd_IndconcNormRange, one for each observable and shared by all 19 conditions: two profiled sigmas. Each observable carries its own "sigma_pool" and
# every loss element the same "sigma_block" (Optimizer_settings.py), so the sigma of an observable is one value over the conditions.
SIGMA = {"Bacnorm": "sd_Bacnorm", "IndconcNormRange": "sd_IndconcNormRange"}


def no_optimization(replicate):
    return {}


def Beer_loss_config(replicate):
    """PEtab's two observables (rules of the model) against the measured culture and reporter, with the noise parameter of each."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "sigma_pool":        SIGMA[name],
    } for name in observable_ids()]}
