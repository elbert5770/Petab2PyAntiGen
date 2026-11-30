from antimony_modules.Signaling.insulin_receptor_Brannmark_JBC2010 import observable_ids


def observed_species(r):
    """The result columns of every replicate: time and the four data series (rules of the model; AMICI differentiates only those). The compiled AMICI model is fixed by its outputs, so
    replicates that differ in inputs and data only can share one build (``share_models`` in Optimizer_settings.GRADIENT)."""
    return ["time"] + observable_ids()
