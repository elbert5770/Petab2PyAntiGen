from antimony_modules.Signaling.tgfb_smad_Lucarelli_CellSystems2018 import OBSERVABLE_IDS


def all_observables(r):
    """Every replicate observes all 65 observables, so that one compiled AMICI model serves all 16 conditions (the loss reads only the ones a condition measured)."""
    return ["time"] + list(OBSERVABLE_IDS)
