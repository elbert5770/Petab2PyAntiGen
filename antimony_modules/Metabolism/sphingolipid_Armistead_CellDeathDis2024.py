"""Sphingolipid metabolism in zebrafish larvae, with and without the Hai1a mutation (Armistead et al., Cell Death Dis 2024; PEtab id Armistead_CellDeathDis2024).

Four concentrations in one compartment of volume 1 and eight reactions:

    -> Sphinga         k00 * (1 + S_on * alpha_cer)            de novo production of sphinganine, with the feedback of ceramide (``alpha_cer`` < 0) in the wild type
    Sphinga -> Cer     k0 * Sphinga
    Cer <-> Sphingo    k1 * Cer, k2 * Sphingo                  ceramide and sphingosine
    Cer ->             k_d * Cer                               degradation
    Sphingo -> S1P     k3 * (1 - S_on * alpha_hai1a) * Sphingo sphingosine phosphorylation, inhibited (``alpha_hai1a``) in the wild type
    S1P -> Sphingo     k4 * S1P
    S1P ->             k5 * S1P

``S_on`` is 1 in the wild type and 0 in the Hai1a deletion mutant: the one switch of the two conditions, which also start from their own measured concentrations (``init_Cer``, ``init_Sphinga``,
``init_Sphingo``, ``init_S1P``). PEtab's four observables are the concentrations; the noise is proportional to the signal, ``sigma = sd_<observable> * <observable>`` with the four ``sd`` estimated: the
model's own rule ``noise_<observable>``, which the loss reads as the sigma of every point (``noise_variable``), so the ``sd`` are fitted like the rate constants.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cell"
SPECIES = ("Sphinga", "Cer", "Sphingo", "S1P")


def observable_ids():
    return [f"{s}_obs" for s in SPECIES]


def noise_ids():
    return [f"noise_{o}" for o in observable_ids()]


class Sphingolipid_Armistead_CellDeathDis2024(PyAntiGenModule):
    """The eight reactions of the SBML."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731
        Sphinga, Cer, Sphingo, S1P = (S(x) for x in SPECIES)
        self.add_reaction("R1_Sphinga_synthesis", [], [Sphinga], "custom", f"V_{COMP} * k00 * (1 + S_on * alpha_cer)")
        self.add_reaction("R2_Sphinga_to_Cer", [Sphinga], [Cer], "MA", "k0")
        self.add_reaction("R3_Cer_to_Sphingo", [Cer], [Sphingo], "MA", "k1")
        self.add_reaction("R4_Sphingo_to_Cer", [Sphingo], [Cer], "MA", "k2")
        self.add_reaction("R5_Cer_degradation", [Cer], [], "MA", "k_d")
        self.add_reaction("R6_Sphingo_to_S1P", [Sphingo], [S1P], "custom", f"V_{COMP} * k3 * (1 - S_on * alpha_hai1a) * {Sphingo}")
        self.add_reaction("R7_S1P_to_Sphingo", [S1P], [Sphingo], "MA", "k4")
        self.add_reaction("R8_S1P_degradation", [S1P], [], "MA", "k5")


class Observables_Armistead_CellDeathDis2024(PyAntiGenModule):
    """PEtab's four observables (the concentrations) and their noise, proportional to the signal."""

    def build(self):
        for s in SPECIES:
            self.add_rule(f"{s}_obs := {s}_{COMP} / V_{COMP}")
            self.add_rule(f"noise_{s}_obs := sd_{s}_obs * {s}_obs")
