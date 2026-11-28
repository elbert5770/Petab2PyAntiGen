"""HIV-1 dynamics after a protease inhibitor (Perelson et al., Science 1996).

Infected cells ``Tstar`` are produced by infectious virus ``Vin`` infecting a fixed pool of target cells (``K0 * T0 * Vin``) and die at ``delta``; they
release ``NN`` virions per death, all of them non-infectious (``Vni``), because the drug blocks maturation. Both kinds of virus are cleared at ``c`` and
the total virus (``Virus``, PEtab's ``V``: what is measured) loses one virion for each clearance:

    -> Tstar                 infection of the target cells, K0 * T0 * Vin
    Tstar -> .               death of an infected cell, delta
    -> Virus + Vni           virions released by that death, NN * delta * Tstar
    Virus + Vin -> .         clearance of an infectious virion, c * Vin
    Virus + Vni -> .         clearance of a non-infectious virion, c * Vni

(the SBML writes the clearance of the two kinds as two reactions that also consume ``V``). PEtab measures ``log10(V)`` and estimates ``c``, ``delta`` and
the noise; ``NN``, ``T0`` and ``K0`` are fixed. The species is called ``Virus``, not ``V``: ``V_Default`` is the compartment's volume. The one compartment has size one, so a species in a rule is its number as it is in a rate law.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Default"


def sp(name):
    return f"{name}_{COMP}"


class ViralDynamics_Perelson_Science1996(PyAntiGenModule):
    """The five reactions."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{sp(s)}]" for s in reactants), " + ".join(f"[{sp(s)}]" for s in products), "custom", rate)

        rxn("infection", [], ["Tstar"], f"K0 * T0 * {sp('Vin')}")
        rxn("cell_death", ["Tstar"], [], f"delta * {sp('Tstar')}")
        rxn("release", [], ["Virus", "Vni"], f"delta * NN * {sp('Tstar')}")
        for virion in ("Vin", "Vni"):                                          # infectious and non-infectious virions are cleared alike
            rxn(f"clearance_{virion}", ["Virus", virion], [], f"c * {sp(virion)}")


class Observables_Perelson_Science1996(PyAntiGenModule):
    """PEtab's one observable, the total virus on a log10 scale (PEtab's ``observableTransformation = log10`` with normal noise on that scale)."""

    def build(self):
        self.add_rule(f"task0_model0_perelson1_V := log10({sp('Virus')})")
