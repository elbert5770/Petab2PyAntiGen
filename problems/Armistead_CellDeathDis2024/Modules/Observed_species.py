from antimony_modules.Metabolism.sphingolipid_Armistead_CellDeathDis2024 import noise_ids, observable_ids


def all_observables(r):
    """The result columns of every replicate: time, PEtab's four observables (rules of the model) and the noise rules that give the sigma of each point."""
    return ["time"] + observable_ids() + noise_ids()
