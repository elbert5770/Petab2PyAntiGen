from antimony_modules.Epidemic.sir_Bertozzi_PNAS2020 import observable_ids


def observed_species(r):
    """The result columns of every replicate: time and both observables (rules of the model; AMICI differentiates only those). The compiled AMICI model is fixed by its outputs, so the two states can
    share one build (``share_models`` in Optimizer_settings.GRADIENT)."""
    return ["time"] + observable_ids()
