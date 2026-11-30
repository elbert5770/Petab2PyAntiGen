from antimony_modules.Immunology.t_cell_response_Crauste_CellSystems2017 import observable_ids

# PEtab's noise is a number in each row of measurements.tsv (290, 64, ...): a sigma declared for every measurement, in the data file next to it (sigma_<observable>), nothing estimated.


def no_optimization(replicate):
    return {}


def Crauste_loss_config(replicate):
    """PEtab's four observables with the sigma given on each measurement."""
    return {"observables": [{
        "observed_variable": name,
        "data_column":       name,
        "time_column":       "time",
        "data_dict_key":     replicate["Label"],
        "noise_column":      f"sigma_{name}",
    } for name in observable_ids()]}
