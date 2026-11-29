# PEtab's noise is the number 1 on every measurement: a sigma declared for each (nothing estimated), as the observable of the condition's own cell line.

def no_optimization(replicate):
    return {}


def Froehlich_loss_config(replicate):
    """The condition's one measurement, with sigma 1."""
    name = f"proliferation_{replicate['cellline']}"
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "sigma_method":      "fixed",
        "sigma_value":       1.0,
    }]}
