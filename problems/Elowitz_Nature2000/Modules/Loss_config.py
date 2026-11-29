# PEtab estimates one noise parameter, sigma, shared by every measurement: one profiled sigma, on the log10 scale of the observable (the loss element's one observable entry).

def no_optimization(replicate):
    return {}


def Elowitz_loss_config(replicate):
    """The fluorescence, on its log10 scale, with one estimated sigma."""
    return {"observables": [{
        "observed_variable": "fluorescence",
        "data_column":       "fluorescence",
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    }]}
