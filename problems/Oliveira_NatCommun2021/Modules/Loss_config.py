# PEtab's noise is a parameter fixed at 1 for each observable (sd_cumulative_deaths, sd_cumulative_cases: estimate = 0): a declared sigma of 1 on the counts.
SIGMA = 1.0
OBSERVABLES = ("cumulative_deaths", "cumulative_cases")


def no_optimization(replicate):
    return {}


def Oliveira_loss_config(replicate):
    """The two observables, deaths and symptomatic cases so far, with normal noise of sigma 1."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "sigma_method":      "fixed",
        "sigma_value":       SIGMA,
    } for name in OBSERVABLES]}
