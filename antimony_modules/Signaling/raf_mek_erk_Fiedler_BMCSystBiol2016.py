"""The Raf - MEK - ERK cascade with negative feedback, and the inhibitors sorafenib and UO126 (Fiedler et al., BMC Systems Biology 2016; PEtab id Fiedler_BMCSystBiol2016).

Three kinases are activated by phosphorylation in a chain, each deactivated at a constant rate; ERK feeds back on the activation of Raf, and each inhibitor competes with the
activation of the kinase it acts on:

    RAF  -> pRAF     K_1 * k1max / (K_1 + pERK)             feedback: active ERK slows it
    pRAF -> RAF      k2
    MEK  -> pMEK     pRAF * k3 * K_2 / (K_2 + Sorafenib)    sorafenib inhibits Raf's activation of MEK
    pMEK -> MEK      k4
    ERK  -> pERK     pMEK * k5 * K_3 / (K_3 + UO126)        UO126 inhibits MEK's activation of ERK
    pERK -> ERK      k6

``k1max`` is a function of time, ``k10 - k11 * exp(-t/tau2) * (exp(-t/tau1) - 1)``: from k10 at t = 0 it overshoots and returns (a transient of the stimulus). ``t`` is the time since the
experiment started; PyAntiGen pre-equilibrates first, so the clock starts at ``t_start``, the end of the pre-equilibration, and runs 0 before (``clock`` below).

The SBML starts every species at the analytic steady state of the cascade without inhibitors and with k1max = k10 (six long closed-form expressions of the parameters); that state is the
fixed point of this model at k1max = k10, and a pre-equilibration reaches it to 1e-15 (``test_the_pre_equilibration_is_the_sbml_initial_state``). The species start here at their totals
(``RAF_total``, ``MEK_total``, ``ERK_total`` for the unphosphorylated forms, 0 for the others), the inhibitors are off until the end of the pre-equilibration, and an event switches on
the one that a condition has.

PEtab's observables are the phosphorylated MEK and ERK times a scale that belongs to each of four gels (``s_pErk_20140430_gel1`` ...), and the noise of a measurement is the product of that
scale and a sigma of the observable: ``noise_<observable>_<gel> := s_<observable>_<gel> * sigma_<observable>``, a rule of the model (all of them estimated).
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"
GELS = ("20140430_gel1", "20140505_gel1", "20140430_gel2", "20140505_gel2")
OBSERVABLES = {"pErk": "pERK", "pMek": "pMEK"}


def observable_ids():
    """One result column per observable and gel, ``<observable>_<gel>``: the gel's scale times the species."""
    return [f"{o}_{g}" for o in OBSERVABLES for g in GELS]


def noise_ids():
    return [f"noise_{o}" for o in observable_ids()]


class RafMekErk_Fiedler_BMCSystBiol2016(PyAntiGenModule):
    """The six reactions and the clock of k1max."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        rxn("RAF_activation", ["RAF"], ["pRAF"], f"K_1 * {S('RAF')} * k1max / (K_1 + {S('pERK')})")
        rxn("pRAF_deactivation", ["pRAF"], ["RAF"], f"k2 * {S('pRAF')}")
        rxn("MEK_activation", ["MEK"], ["pMEK"], f"K_2 * {S('MEK')} * k3 * {S('pRAF')} / (K_2 + Sorafenib)")
        rxn("pMEK_deactivation", ["pMEK"], ["MEK"], f"k4 * {S('pMEK')}")
        rxn("ERK_activation", ["ERK"], ["pERK"], f"{S('ERK')} * K_3 * k5 * {S('pMEK')} / (K_3 + UO126)")
        rxn("pERK_deactivation", ["pERK"], ["ERK"], f"k6 * {S('pERK')}")
        self.add_rule("clock := piecewise(0, time < t_start, time - t_start)")
        self.add_rule("k1max := k10 - k11 * exp(-clock / tau2) * (exp(-clock / tau1) - 1)")


class Observables_Fiedler_BMCSystBiol2016(PyAntiGenModule):
    """The scaled observables of each gel and the sigma of each."""

    def build(self):
        for o, species in OBSERVABLES.items():
            for g in GELS:
                self.add_rule(f"{o}_{g} := s_{o}_{g} * {species}_{COMP}")
                self.add_rule(f"noise_{o}_{g} := s_{o}_{g} * sigma_{o}")
