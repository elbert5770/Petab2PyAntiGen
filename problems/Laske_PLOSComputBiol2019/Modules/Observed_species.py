from antimony_modules.Virology.influenza_replication_Laske_PLOSComputBiol2019 import FRAC_NUC_SD, LOG_OBSERVABLES

OBSERVABLES = tuple(LOG_OBSERVABLES) + tuple(FRAC_NUC_SD)


def all_observables(r):
    """Every replicate observes all 13 observables and the sigma of each, so that one compiled AMICI model serves the three conditions (the loss reads only the ones
    a condition measured)."""
    return ["time"] + list(OBSERVABLES) + [f"noise_{o}" for o in OBSERVABLES]
