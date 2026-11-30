"""Insulin signalling through the receptor, IRS1 and a feedback (Brannmark et al., J Biol Chem 2010; PEtab id Brannmark_JBC2010).

Nine species in one compartment (SBML: ``cyt``, volume 1, so the amounts are the concentrations the rates are written in) and eleven reactions:

    IR  <-> IRins  -> IRp  -> IRiP -> IRi -> IR           the receptor binds insulin (``insulin * k1a``, plus a basal ``k1aBasic``), is phosphorylated (IRp),
                    IRp -> IR                             internalised (IRiP, dephosphorylated by the feedback X: ``k1e + k1f * Xp / (Xp + 1)``) and recycled
    IRS -> IRSiP -> IRS                                   IRS1 is phosphorylated by IRp and IRiP (``k21 * (IRp + k22 * IRiP)``) and dephosphorylated (``km2``)
    X   -> Xp -> X                                        the feedback X is activated by phosphorylated IRS1 (``k3``) and decays (``km3``)

The input is insulin: PEtab's rule ``insulin := insulin_dose_1 * piecewise(0, time - insulin_time_1 < 0, 1) + insulin_dose_2 * piecewise(0, time - insulin_time_2 < 0, 1)``, written here as
the sum of two levels that events switch on (``insulin_level_1``, ``insulin_level_2``, both 0 in the pre-equilibration, which has no insulin). Initial amounts are the SBML's (its steady state
at its own parameters); every condition is pre-equilibrated from them.

PEtab's three observables carry a fitted scale that differs by data series (observableParameter1 = ``k_IRP_1Step``, ``k_IRSiP_1Step``, ``k_IRSiP_2Step``, ``k_IRSiP_DosR``): one rule per series,
named after PEtab's observable and the series.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"
# the observable rule of each data series: name -> expression (the scales are ordinary fitted parameters)
OBSERVABLES = {
    "IR1_P_1Step": f"k_IRP_1Step * (IRp_{COMP} + IRiP_{COMP})",
    "IRS1_P_1Step": f"k_IRSiP_1Step * IRSiP_{COMP}",
    "IRS1_P_2Step": f"k_IRSiP_2Step * IRSiP_{COMP}",
    "IRS1_P_DosR": f"k_IRSiP_DosR * IRSiP_{COMP}",
}


def observable_ids():
    return list(OBSERVABLES)


class InsulinReceptor_Brannmark_JBC2010(PyAntiGenModule):
    """The 11 reactions of the SBML and the insulin rule."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        rxn("IR_binds_insulin", ["IR"], ["IRins"], f"{S('IR')} * (k1aBasic + insulin * k1a)")
        rxn("IRins_dissociates", ["IRins"], ["IR"], f"{S('IRins')} * k1b")
        rxn("IRins_phosphorylated", ["IRins"], ["IRp"], f"{S('IRins')} * k1c")
        rxn("IRp_internalised", ["IRp"], ["IRiP"], f"{S('IRp')} * k1d")
        rxn("IRiP_dephosphorylated", ["IRiP"], ["IRi"], f"{S('IRiP')} * (k1e + {S('Xp')} * k1f / ({S('Xp')} + 1))")            # the feedback Xp is a modifier
        rxn("IRp_recycled", ["IRp"], ["IR"], f"{S('IRp')} * k1g")
        rxn("IRi_recycled", ["IRi"], ["IR"], f"{S('IRi')} * k1r")
        rxn("IRS_phosphorylated", ["IRS"], ["IRSiP"], f"{S('IRS')} * k21 * ({S('IRp')} + {S('IRiP')} * k22)")                   # IRp and IRiP are modifiers
        rxn("IRSiP_dephosphorylated", ["IRSiP"], ["IRS"], f"{S('IRSiP')} * km2")
        rxn("X_activated", ["X"], ["Xp"], f"{S('IRSiP')} * {S('X')} * k3")                                                        # IRSiP is a modifier
        rxn("Xp_deactivated", ["Xp"], ["X"], f"{S('Xp')} * km3")

        self.add_rule("insulin := insulin_level_1 + insulin_level_2")


class Observables_Brannmark_JBC2010(PyAntiGenModule):
    """PEtab's observables, one rule per data series."""

    def build(self):
        for name, expr in OBSERVABLES.items():
            self.add_rule(f"{name} := {expr}")
