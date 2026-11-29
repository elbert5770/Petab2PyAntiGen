from antimony_modules.Signaling.egf_akt_s6_Fujita_SciSignal2010 import observable_ids


def observed_species(r):
    """The result columns: time and PEtab's three observables (AMICI differentiates only those)."""
    return ["time"] + observable_ids()
