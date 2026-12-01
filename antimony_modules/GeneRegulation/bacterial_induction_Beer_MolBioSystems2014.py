"""Growth of a bacterial culture and the induction of a reporter by glucose (Beer et al., Molecular BioSystems 2014; PEtab id Beer_MolBioSystems2014).

Four concentrations in one compartment of volume 1 and four rates (the SBML writes each as a reaction with no reactant, a source of one species):

    Bac    dBac/dt  = beta * lag * Bac * (Bacmax - Bac) / Bacmax            logistic growth of the culture, switched on at the lag time tau
    Glu    dGlu/dt  = - ksyn * Bac * Glu                                    glucose consumed by the bacteria
    cGlu   dcGlu/dt = ksyn * Bac * Glu - kdim * cGlu^2                      a product of the glucose that dimerises (the dimer is the inducer)
    Ind    dInd/dt  = kdim * cGlu^2 - kdegi * Ind                           the induced reporter, degraded at kdegi

``lag`` is PEtab's rule ``lag := piecewise(0, time - tau < 0, 1)``: growth starts at the fitted lag time ``tau``. The initial culture ``init_Bac`` is estimated (one value for all conditions); glucose
starts at 10, the other two at 0. The rates are written as sources of the species they change (no reactant), as in the SBML: the engine keeps them as reactions of the species' amounts.

Each of the 19 conditions (a strain, ``wt`` or ``T1``, ``T3``, ``T5``, and an experiment) has its own ``Bacmax``, ``beta`` and ``tau`` and shares ``kdegi``, ``kdim`` and ``ksyn`` with the other experiments
of its strain: the conditions table names the estimated parameter for each (``Bacmax_typeIDT1_ExpID1``, ``kdim_typeIDT1``, ...), and the hooks set the model's parameters of the same names without
the suffix. PEtab's two observables are the culture and the reporter (``Bacnorm = Bac``, ``IndconcNormRange = Ind``), each with an estimated standard deviation shared by all conditions.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Medium"
OBSERVABLES = {"Bacnorm": "Bac", "IndconcNormRange": "Ind"}


def observable_ids():
    return list(OBSERVABLES)


class BacterialInduction_Beer_MolBioSystems2014(PyAntiGenModule):
    """The four reactions of the SBML and the lag switch."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, reactants, products, "custom", f"V_{COMP} * ({rate})")

        Bac, Glu, cGlu, Ind = S("Bac"), S("Glu"), S("cGlu"), S("Ind")
        rxn("Bac_growth", [], [Bac], f"{Bac} * beta * lag * (Bacmax - {Bac}) / Bacmax")
        rxn("Glu_consumption", [], [Glu], f"-{Bac} * {Glu} * ksyn")
        rxn("cGlu_synthesis", [], [cGlu], f"{Bac} * {Glu} * ksyn - {cGlu}^2 * kdim")
        rxn("Ind_synthesis", [], [Ind], f"{cGlu}^2 * kdim - {Ind} * kdegi")
        self.add_rule("lag := piecewise(0, time - tau < 0, 1)")


class Observables_Beer_MolBioSystems2014(PyAntiGenModule):
    """PEtab's two observables: the culture and the reporter."""

    def build(self):
        for name, species in OBSERVABLES.items():
            self.add_rule(f"{name} := {species}_{COMP}")
