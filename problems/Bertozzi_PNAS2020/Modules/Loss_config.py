# PEtab's noise is the estimated parameter sd_I_CA (sd_I_NY) itself, the standard deviation of the state's counts (``noiseFormula = sd_I_CA``, no placeholder): one profiled sigma per state, the
# engine's concentrated likelihood. Each state's replicate has its one observable and one block.


def no_optimization(replicate):
    return {}


def Bertozzi_loss_config(replicate):
    """The state's observable (y_I_CA for u_CA, y_I_NY for u_NY: the infected) against its daily counts."""
    name = "y_I_" + replicate["Label"].split("_")[1]
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    }]}
