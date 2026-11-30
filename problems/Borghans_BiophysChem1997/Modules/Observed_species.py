from antimony_modules.Calcium.ip3_calcium_oscillator_Borghans_BiophysChem1997 import observable_ids


def observed_species(r):
    """The result columns: time and PEtab's one observable (a rule of the model; AMICI differentiates only it)."""
    return ["time"] + observable_ids()
