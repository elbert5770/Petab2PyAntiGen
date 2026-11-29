from antimony_modules.Signaling.pan_cancer_Froehlich_CellSystems2018 import observable_ids


def all_observables(r):
    """The result columns of every replicate: time and the 143 cell lines' observables, not only the replicate's own. The compiled AMICI model is fixed by its outputs, so replicates
    of different cell lines can share one build (``share_models``); AMICI's cost is in the 1,229 states, not in 143 output rules."""
    return ["time"] + observable_ids()
