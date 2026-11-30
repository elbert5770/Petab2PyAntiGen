from antimony_modules.Signaling.erbb_network_Chen_MSB2009 import OBSERVABLES


def observed_phospho(r):
    """The result columns: time and PEtab's three observables (rules of the model: sums of species over a fitted total; AMICI differentiates only them)."""
    return ["time"] + list(OBSERVABLES)
