"""EGF to EGFR, Akt and S6 in PC12 cells (Fujita et al., Science Signaling 2010; PEtab id Fujita_SciSignal2010).

EGF binds the receptor, the bound receptor phosphorylates itself, and the phosphorylated receptor activates Akt, which phosphorylates the ribosomal protein S6:

    EGFR + EGF <-> EGF_EGFR -> pEGFR -> (degraded)           binding and phosphorylation of the receptor
    pEGFR + Akt <-> pEGFR_Akt -> pEGFR + pAkt                the receptor makes phosphorylated Akt
    pAkt -> Akt
    pAkt + S6 <-> pAkt_S6 -> pAkt + pS6                      Akt makes phosphorylated S6
    pS6 -> S6
    EGFR -> (degraded),  (made) -> EGFR                      turnover of the receptor, at the same rate constant

The receptor's synthesis rate is the constant ``EGFR_basal`` (68,190: a number in the SBML's rate law) times its turnover constant. EGF is a parameter that each experiment sets to the
concentration of its step (PEtab's rule ``EGF := piecewise(EGF_rate * time + EGF_0, time <= EGF_end, 0)`` with ``EGF_rate`` = 0 and ``EGF_end`` = 3600, the last measurement time, in the six
conditions that have data; the ten pulse and ramp conditions have no measurements and are not in the model: ``test_what_the_conversion_relies_on_in_the_conditions``).

PEtab's three observables are a fitted scale times a sum of species (phosphorylated Akt, phosphorylated EGFR, phosphorylated S6); they are the rules here, the scales ordinary parameters.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cell"
OBSERVABLES = {
    "pAkt_tot": "scaling_pAkt_tot * (pAkt_Cell + pAkt_S6_Cell)",
    "pEGFR_tot": "scaling_pEGFR_tot * (pEGFR_Cell + pEGFR_Akt_Cell)",
    "pS6_tot": "scaling_pS6_tot * pS6_Cell",
}


def observable_ids():
    return list(OBSERVABLES)


class EgfAktS6_Fujita_SciSignal2010(PyAntiGenModule):
    """The 11 reactions of the SBML."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        rxn("EGF_binding", ["EGFR"], ["EGF_EGFR"], f"(EGF * {S('EGFR')} * reaction_1_k1 - {S('EGF_EGFR')} * reaction_1_k2)")
        rxn("pEGFR_Akt_binding", ["pEGFR", "Akt"], ["pEGFR_Akt"], f"({S('Akt')} * {S('pEGFR')} * reaction_2_k1 - {S('pEGFR_Akt')} * reaction_2_k2)")
        rxn("pAkt_release", ["pEGFR_Akt"], ["pEGFR", "pAkt"], f"{S('pEGFR_Akt')} * reaction_3_k1")
        rxn("pEGFR_degradation", ["pEGFR"], [], f"{S('pEGFR')} * reaction_4_k1")
        rxn("pAkt_S6_binding", ["pAkt", "S6"], ["pAkt_S6"], f"({S('S6')} * {S('pAkt')} * reaction_5_k1 - {S('pAkt_S6')} * reaction_5_k2)")
        rxn("pS6_release", ["pAkt_S6"], ["pAkt", "pS6"], f"{S('pAkt_S6')} * reaction_6_k1")
        rxn("pAkt_dephosphorylation", ["pAkt"], ["Akt"], f"{S('pAkt')} * reaction_7_k1")
        rxn("pS6_dephosphorylation", ["pS6"], ["S6"], f"{S('pS6')} * reaction_8_k1")
        rxn("EGFR_phosphorylation", ["EGF_EGFR"], ["pEGFR"], f"{S('EGF_EGFR')} * reaction_9_k1")
        rxn("EGFR_degradation", ["EGFR"], [], f"{S('EGFR')} * EGFR_turnover")
        rxn("EGFR_synthesis", [], ["EGFR"], "EGFR_basal * EGFR_turnover")


class Observables_Fujita_SciSignal2010(PyAntiGenModule):
    """PEtab's three observables."""

    def build(self):
        for name, expr in OBSERVABLES.items():
            self.add_rule(f"{name} := {expr}")
