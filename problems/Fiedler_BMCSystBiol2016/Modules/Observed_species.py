from antimony_modules.Signaling.raf_mek_erk_Fiedler_BMCSystBiol2016 import observable_ids, noise_ids


def all_observables(r):
    """The result columns of every replicate: time, the eight observables (two readouts, four gels) and their sigmas, not only the ones the replicate has data for (one compiled AMICI model)."""
    return ["time"] + observable_ids() + noise_ids()
