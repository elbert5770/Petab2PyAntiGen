from antimony_modules.Histone.h4_acetylation_Blasi_CellSystems2016 import observable_ids


def observed_species(r):
    """The result columns: time and PEtab's fifteen observables (log rules of the model; AMICI differentiates only those)."""
    return ["time"] + observable_ids()
