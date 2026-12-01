from antimony_modules.GeneRegulation.bacterial_induction_Beer_MolBioSystems2014 import observable_ids


def observed_species(r):
    """The result columns of every replicate: time and PEtab's two observables (rules of the model; AMICI differentiates only those). The compiled AMICI model is fixed by its outputs, so the 19
    conditions share one build (``share_models`` in Optimizer_settings.GRADIENT)."""
    return ["time"] + observable_ids()
