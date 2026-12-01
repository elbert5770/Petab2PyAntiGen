from antimony_modules.Signaling.jak_stat5_cis_socs3_Bachmann_MSB2011 import noise_ids, observable_ids


def all_observables(r):
    """The result columns of every replicate: time, the 48 readout series (rules of the model) and the noise rules of the pSTAT5 and tSTAT5 series, not only the ones the replicate has data for. The
    compiled AMICI model is fixed by its outputs, so the 36 conditions share one build (``share_models`` in Optimizer_settings.GRADIENT)."""
    return ["time"] + observable_ids() + noise_ids()
