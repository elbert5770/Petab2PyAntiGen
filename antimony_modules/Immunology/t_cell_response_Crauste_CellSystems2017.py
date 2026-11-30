"""The CD8 T-cell response to an infection (Crauste et al., Cell Systems 2017; PEtab id Crauste_CellSystems2017).

Four cell types and the pathogen, counted per animal; all in one compartment (SBML: ``default``, volume 1), so the amounts are the concentrations the rates are written in:

    Naive (N)  ->  EarlyEffector (E)  ->  LateEffector (L)  ->  Memory (M)         the differentiation chain, driven by the pathogen P at its first step
    P          grows (rho_P * P^2) and is killed by E and by L, and decays (mu_P)

    N      decays at mu_N * N and becomes E at delta_NE * N * P
    E      proliferates at rho_E * E * P, dies at mu_EE * E^2, becomes L at delta_EL * E
    L      dies at mu_LL * L^2 and is killed by E at mu_LE * E * L, becomes M at delta_LM * L
    P      grows at rho_P * P^2, is cleared at mu_PE * E * P + mu_PL * L * P + mu_P * P

The pathogen enters the rate laws without being consumed (the SBML lists it as a modifier): the reaction's rate is a custom law, so the module states it as one. Initial amounts are fixed:
8090 naive cells and 1 unit of pathogen (``_InitialConditions.csv``). PEtab's four observables are the four cell types, each with a sigma declared in every measurement row.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Default"
CELLS = ("Naive", "EarlyEffector", "LateEffector", "Memory")


def observable_ids():
    """PEtab's four observables (observable_<cell type>): rules of the model that equal the cell types."""
    return [f"observable_{c}" for c in CELLS]


class TCellResponse_Crauste_CellSystems2017(PyAntiGenModule):
    """The 12 reactions."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731
        N, E, L, P = S("Naive"), S("EarlyEffector"), S("LateEffector"), S("Pathogen")

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        rxn("Naive_death", ["Naive"], [], f"{N} * mu_N")
        rxn("Naive_to_EarlyEffector", ["Naive"], ["EarlyEffector"], f"{N} * {P} * delta_NE")        # the pathogen drives it and is not consumed
        rxn("EarlyEffector_proliferation", [], ["EarlyEffector"], f"{E} * {P} * rho_E")
        rxn("EarlyEffector_death", ["EarlyEffector"], [], f"{E}^2 * mu_EE")
        rxn("EarlyEffector_to_LateEffector", ["EarlyEffector"], ["LateEffector"], f"{E} * delta_EL")
        rxn("LateEffector_death", ["LateEffector"], [], f"{L}^2 * mu_LL")
        rxn("LateEffector_killed_by_EarlyEffector", ["LateEffector"], [], f"{E} * {L} * mu_LE")
        rxn("LateEffector_to_Memory", ["LateEffector"], ["Memory"], f"{L} * delta_LM")
        rxn("Pathogen_growth", [], ["Pathogen"], f"{P}^2 * rho_P")
        rxn("Pathogen_killed_by_EarlyEffector", ["Pathogen"], [], f"{E} * {P} * mu_PE")
        rxn("Pathogen_killed_by_LateEffector", ["Pathogen"], [], f"{L} * {P} * mu_PL")
        rxn("Pathogen_decay", ["Pathogen"], [], f"{P} * mu_P")


class Observables_Crauste_CellSystems2017(PyAntiGenModule):
    """PEtab's four observables: the cell types themselves."""

    def build(self):
        for c in CELLS:
            self.add_rule(f"observable_{c} := {c}_{COMP}")
