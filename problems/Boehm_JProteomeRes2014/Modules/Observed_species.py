from antimony_modules.Signaling.jak_stat5_Boehm_JProteomeRes2014 import observable_ids


def observed_species(r):
    """The result columns: time and PEtab's three observables (rules of the model; AMICI differentiates only those)."""
    return ["time"] + observable_ids()
