# PEtab's noise: sigma = sqrt(sigma_a^2 + (sigma_b * y)^2), both estimated and shared by the two conditions. It is the model's own rule sigma_tumor_num (the
# module), read at every data time as the sigma of that point: ``noise_variable``. sigma_a and sigma_b are fitted like any other parameter.


def no_optimization(replicate):
    return {}


def Liu_loss_config(replicate):
    """PEtab's one observable, the tumour's cells, with the sigma its own rule gives."""
    return {"observables": [{
        "observed_variable": "tumor_num",
        "data_column":       "tumor_num",
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "noise_variable":    "sigma_tumor_num",
    }]}
