# PEtab estimates one noise parameter, sd_task0_model0_perelson1_V, for the one observable: a single sigma on the log10 scale, profiled out
# (bounded by PEtab to 1e-10 .. 1e10, which never binds).

def no_optimization(replicate):
    return {}


def Perelson_loss_config(replicate):
    """PEtab's one observable, log10(V), with normal noise on that scale; sigma is estimated."""
    return {"observables": [{
        "observed_variable": "task0_model0_perelson1_V",
        "data_column":       "task0_model0_perelson1_V",
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
    }]}
