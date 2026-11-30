"""STAT5A and STAT5B phosphorylation, dimerisation and nuclear shuttling after Epo stimulation (Boehm et al., J Proteome Res 2014; PEtab id Boehm_JProteomeRes2014).

Eight species in two compartments, the cytosol (volume 1.4) and the nucleus (0.45); the amounts are the concentrations times the volume, and every rate law below is a rate of change of an amount (the
SBML's ``cyt * ...`` factor is ``V_Cyt`` here, a species in a rate law is its concentration):

    2 STAT5A -> pApA            V_Cyt * Epo * STAT5A^2 * k_phos         phosphorylation and dimerisation, driven by the receptor's Epo signal
    STAT5A + STAT5B -> pApB     V_Cyt * Epo * STAT5A * STAT5B * k_phos
    2 STAT5B -> pBpB            V_Cyt * Epo * STAT5B^2 * k_phos
    pApA -> nucpApA             V_Cyt * k_imp_homo * pApA               import into the nucleus (homodimers share one rate, the heterodimer has its own)
    pApB -> nucpApB             V_Cyt * k_imp_hetero * pApB
    pBpB -> nucpBpB             V_Cyt * k_imp_homo * pBpB
    nucpApA -> 2 STAT5A         V_Nuc * k_exp_homo * nucpApA            export, dephosphorylated and dissociated
    nucpApB -> STAT5A + STAT5B  V_Nuc * k_exp_hetero * nucpApB
    nucpBpB -> 2 STAT5B         V_Nuc * k_exp_homo * nucpBpB

The Epo signal is a rule of time, ``Epo = Epo_0 * exp(-Epo_degradation_BaF3 * time)`` (``Epo_0`` is the 1.25e-7 of the SBML's rule). The initial concentrations are ``STAT5_total * ratio`` of STAT5A and
``STAT5_total * (1 - ratio)`` of STAT5B (``STAT5_total`` = 207.6 and the fixed ``ratio`` = 0.693 of the SBML's initial assignments), initial assignments in ``_InitialConditions.csv`` that read the
cytosol's volume to give amounts. PEtab's three observables are ratios of cytosolic concentrations (the percentage of STAT5A or STAT5B that is phosphorylated, and of the total that is STAT5A, measured
with an antibody of relative sensitivity ``specC17``), rules of the model.
"""
from pyantigen.generate.module_base import PyAntiGenModule

CYT = "Cyt"
NUC = "Nuc"


def observable_ids():
    return ["pSTAT5A_rel", "pSTAT5B_rel", "rSTAT5A_rel"]


class JakStat5_Boehm_JProteomeRes2014(PyAntiGenModule):
    """The 9 reactions of the SBML and the Epo input."""

    def build(self):
        S = lambda x: f"{x}_{CYT}"                                                    # noqa: E731
        N = lambda x: f"{x}_{NUC}"                                                    # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, reactants, products, "custom", rate)

        A, B, AB, AA, BB = S("STAT5A"), S("STAT5B"), S("pApB"), S("pApA"), S("pBpB")
        nAA, nAB, nBB = N("nucpApA"), N("nucpApB"), N("nucpBpB")
        rxn("STAT5A_homodimer_phosphorylation", [A, A], [AA], f"V_{CYT} * Epo * {A}^2 * k_phos")
        rxn("STAT5AB_heterodimer_phosphorylation", [A, B], [AB], f"V_{CYT} * Epo * {A} * {B} * k_phos")
        rxn("STAT5B_homodimer_phosphorylation", [B, B], [BB], f"V_{CYT} * Epo * {B}^2 * k_phos")
        rxn("pApA_import", [AA], [nAA], f"V_{CYT} * k_imp_homo * {AA}")
        rxn("pApB_import", [AB], [nAB], f"V_{CYT} * k_imp_hetero * {AB}")
        rxn("pBpB_import", [BB], [nBB], f"V_{CYT} * k_imp_homo * {BB}")
        rxn("nucpApA_export", [nAA], [A, A], f"V_{NUC} * k_exp_homo * {nAA}")
        rxn("nucpApB_export", [nAB], [A, B], f"V_{NUC} * k_exp_hetero * {nAB}")
        rxn("nucpBpB_export", [nBB], [B, B], f"V_{NUC} * k_exp_homo * {nBB}")

        self.add_rule("Epo := Epo_0 * exp(-Epo_degradation_BaF3 * time)")


class Observables_Boehm_JProteomeRes2014(PyAntiGenModule):
    """PEtab's three observables, ratios of cytosolic concentrations (each species divided by the volume)."""

    def build(self):
        c = lambda x: f"({x}_{CYT} / V_{CYT})"                                        # noqa: E731
        A, B, AB, AA, BB = c("STAT5A"), c("STAT5B"), c("pApB"), c("pApA"), c("pBpB")
        self.add_rule(f"pSTAT5A_rel := (100 * {AB} + 200 * {AA} * specC17) / ({AB} + {A} * specC17 + 2 * {AA} * specC17)")
        self.add_rule(f"pSTAT5B_rel := -(100 * {AB} - 200 * {BB} * (specC17 - 1)) / (({B} * (specC17 - 1) - {AB}) + 2 * {BB} * (specC17 - 1))")
        self.add_rule(f"rSTAT5A_rel := (100 * {AB} + 100 * {A} * specC17 + 200 * {AA} * specC17) / "
                      f"(2 * {AB} + {A} * specC17 + 2 * {AA} * specC17 - {B} * (specC17 - 1) - 2 * {BB} * (specC17 - 1))")
