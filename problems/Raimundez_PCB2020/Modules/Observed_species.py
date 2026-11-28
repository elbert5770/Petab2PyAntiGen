from antimony_modules.Signaling.egfr_met_erk_akt_Raimundez_PCB2020 import observable_ids


def all_observables(r):
    """The result columns of every replicate: time and all 79 observables, not only the ones the replicate has data for. The compiled AMICI model is
    fixed by its outputs, so replicates that differ in inputs and data only (the cell line and the inputs are all that distinguish the 170) can share
    one build (``share_models`` in Optimizer_settings.GRADIENT); AMICI's cost is in the 18 states and their sensitivities, not in 79 output rules."""
    return ["time"] + observable_ids()
