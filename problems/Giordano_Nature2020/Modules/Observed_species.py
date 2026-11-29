from antimony_modules.Epidemic.sidarthe_Giordano_Nature2020 import observable_ids


def observed_counts(r):
    """The result columns: time and PEtab's seven observables (AMICI differentiates only those)."""
    return ["time"] + observable_ids()
