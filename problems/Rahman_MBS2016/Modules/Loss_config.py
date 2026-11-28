# PEtab's noise is the number 1 in every row of measurements.tsv: a sigma declared for every measurement (the prevalence is in percent), nothing estimated.
SIGMA = 1.0


def no_optimization(replicate):
    return {}


def Rahman_loss_config(replicate):
    """PEtab's one observable, the prevalence, with normal noise of sigma 1."""
    return {"observables": [{
        "observed_variable": "observable_prevalence",
        "data_column":       "observable_prevalence",
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "sigma_method":      "fixed",
        "sigma_value":       SIGMA,
    }]}
