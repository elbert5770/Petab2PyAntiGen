from antimony_modules.Oncology.dna_damage_response_Alkan_SciSignal2018 import observable_ids


def all_observables(r):
    """The result columns of every replicate: time and PEtab's twelve observables (rules of the model)."""
    return ["time"] + observable_ids()
