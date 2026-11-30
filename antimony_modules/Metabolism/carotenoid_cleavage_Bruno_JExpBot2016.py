"""The cleavage of beta-carotene and its products by carotenoid cleavage enzymes (Bruno et al., J Exp Bot 2016; PEtab id Bruno_JExpBot2016).

Seven apocarotenoid species in one compartment (SBML: ``cyt``, volume 1, so the amounts are the concentrations the rates are written in) and six irreversible first-order steps, each with a
rate constant and a multiplier that the conditions set (1 where the enzyme is present, 0 where it is not, or the fitted factor ``szea``):

    bcar  -> b10 + bio           kb1 * kb1_multiplier * bcar       beta-carotene cleaved in two
    b10   -> bio                 kb2 * kb2_multiplier * b10        beta-apo-10'-carotenal cleaved
    bcry  -> b10 + ohbio         kc1 * kc1_multiplier * bcry       beta-cryptoxanthin
    bcry  -> bio + ohb10         kc2 * kc2_multiplier * bcry
    ohb10 -> ohbio               kc4 * kc4_multiplier * ohb10
    zea   -> ohb10 + ohbio       k5  * k5_multiplier  * zea        zeaxanthin

Each condition of the experiment feeds one substrate (bcar, b10, bcry, ohb10 or zea) and measures the products; the initial amounts are the model parameters ``init_<species>`` (a condition sets
one of them to a fitted amount and leaves the others at 0), written as initial assignments in ``_InitialConditions.csv``. PEtab's observables are the species themselves; ``obio`` has no
measurement and is not in the model.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"
# PEtab observable id -> the species it reads
OBSERVABLES = {"ob10": "b10", "obcar": "bcar", "obcry": "bcry", "oohb10": "ohb10", "ozea": "zea"}


def observable_ids():
    return list(OBSERVABLES)


class CarotenoidCleavage_Bruno_JExpBot2016(PyAntiGenModule):
    """The 6 reactions of the SBML."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, substrate, products, k):
            self.add_reaction(name, [S(substrate)], [S(p) for p in products], "custom", f"V_{COMP} * {S(substrate)} * {k} * {k}_multiplier")

        rxn("bcar_cleavage", "bcar", ["b10", "bio"], "kb1")
        rxn("b10_cleavage", "b10", ["bio"], "kb2")
        rxn("bcry_to_b10", "bcry", ["b10", "ohbio"], "kc1")
        rxn("bcry_to_ohb10", "bcry", ["bio", "ohb10"], "kc2")
        rxn("ohb10_cleavage", "ohb10", ["ohbio"], "kc4")
        rxn("zea_cleavage", "zea", ["ohb10", "ohbio"], "k5")


class Observables_Bruno_JExpBot2016(PyAntiGenModule):
    """PEtab's observables: the species themselves."""

    def build(self):
        for name, species in OBSERVABLES.items():
            self.add_rule(f"{name} := {species}_{COMP}")
