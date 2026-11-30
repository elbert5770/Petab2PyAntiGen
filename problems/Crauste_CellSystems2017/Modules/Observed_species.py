from antimony_modules.Immunology.t_cell_response_Crauste_CellSystems2017 import observable_ids


def observed_cells(r):
    """The result columns: time and PEtab's four observables (rules of the model; AMICI differentiates only them)."""
    return ["time"] + observable_ids()
