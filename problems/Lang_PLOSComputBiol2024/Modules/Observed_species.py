from antimony_modules.CellCycle.cell_cycle_Lang_PLOSComputBiol2024 import PROTEINS

OBSERVABLES = tuple(f"obs_{protein}__{tag}_median" for tag in ("nuc", "cyt") for protein, *_ in PROTEINS)


def all_observables(r):
    """The result columns: time, PEtab's 16 observables and the sigma of each (AMICI differentiates only those)."""
    return ["time"] + list(OBSERVABLES) + [f"noise_{o}" for o in OBSERVABLES]
