from antimony_modules.Signaling.camp_pka_Isensee_JCB2018 import observable_ids, noise_ids


def all_observables(r):
    """The result columns of every replicate: time, the six observables and their six sigmas, not only the one the replicate has data for. The compiled AMICI model
    is fixed by its outputs, so replicates that differ in inputs and data only can share one build (``share_models`` in Optimizer_settings.GRADIENT)."""
    return ["time"] + observable_ids() + noise_ids()
