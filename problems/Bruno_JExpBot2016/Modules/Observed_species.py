from antimony_modules.Metabolism.carotenoid_cleavage_Bruno_JExpBot2016 import observable_ids


def observed_species(r):
    """The result columns: time and PEtab's five observables (rules of the model; AMICI differentiates only those)."""
    return ["time"] + observable_ids()
