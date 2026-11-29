"""The repressilator: a synthetic oscillatory network of three repressors and a reporter (Elowitz and Leibler, Nature 2000; PEtab id Elowitz_Nature2000).

Three genes repress each other in a ring (Z represses X, X represses Y, Y represses Z); each has an mRNA that is made, translated and degraded, and a protein that is made from
the mRNA and degraded. A fourth, the reporter GFP, is made like X's repressed gene and read out as fluorescence:

    X_mRNA   made at  t_unit * (tps_repr + (tps_active - tps_repr) * KM^n / (KM^n + Z_protein^n))     (a Hill repression by Z; the same for Y by X and Z by Y)
    X_mRNA   decays with the half-life tau_mRNA;      X_protein is made at  X_mRNA * eff / tau_mRNA  and decays with the half-life tau_prot
    GFP_mRNA decays with tau_mRNA_GFP; GFP is made at GFP_mRNA * eff_GFP / tau_mRNA_GFP and decays with tau_prot_GFP

``t_unit`` = 60 is the 60 that PEtab's SBML writes into the transcription rate (the time unit is 60 s; the SBML hard-codes it). **The SBML's sixteenth reaction makes GFP itself, not
GFP_mRNA, at the rate of a repressed promoter (the one of Y's mRNA, controlled by X)**: GFP_mRNA is never made and only decays from its initial amount. That is the benchmark's model and is
kept (``test_every_rate_equals_the_sbml_at_random_states`` checks all sixteen).

The fluorescence PEtab measures is ``background + scale * GFP`` on a log10 scale; the rule here is the log10 of it and the data file holds the log10 of each measurement.
The initial amounts are parameters (``init_X_protein`` ...), fitted: ``_InitialConditions.csv`` holds their names for AMICI and ``Update_opt_parameters`` sets the species for RoadRunner.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cell"
GENES = ("X", "Y", "Z")
REPRESSOR = {"X": "Z", "Y": "X", "Z": "Y"}                      # the protein that represses each gene's mRNA


def species_of_initial_amounts():
    """The species that start at a fitted parameter, and the parameter."""
    return {f"{g}_protein_{COMP}": f"init_{g}_protein" for g in GENES} | {f"GFP_{COMP}": "init_GFP"} | \
           {f"{g}_mRNA_{COMP}": f"init_{g}_mRNA" for g in GENES} | {f"GFP_mRNA_{COMP}": "init_GFP_mRNA"}


class Repressilator_Elowitz_Nature2000(PyAntiGenModule):
    """The 16 reactions."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        def promoter(repressor):
            return f"t_unit * tps_repr - KM^n_Hill * (t_unit * tps_repr - t_unit * tps_active) / (KM^n_Hill + {S(repressor)}^n_Hill)"

        for g in GENES:
            rxn(f"{g}_mRNA_decay", [f"{g}_mRNA"], [], f"{S(g + '_mRNA')} * ln(2) / tau_mRNA")
        rxn("GFP_mRNA_decay", ["GFP_mRNA"], [], f"{S('GFP_mRNA')} * ln(2) / tau_mRNA_GFP")
        for g in GENES:
            rxn(f"{g}_translation", [], [f"{g}_protein"], f"{S(g + '_mRNA')} * eff / tau_mRNA")
        rxn("GFP_translation", [], ["GFP"], f"{S('GFP_mRNA')} * eff_GFP / tau_mRNA_GFP")
        for g in GENES:
            rxn(f"{g}_protein_decay", [f"{g}_protein"], [], f"{S(g + '_protein')} * ln(2) / tau_prot")
        rxn("GFP_decay", ["GFP"], [], f"{S('GFP')} * ln(2) / tau_prot_GFP")
        for g in GENES:
            rxn(f"{g}_transcription", [], [f"{g}_mRNA"], promoter(f"{REPRESSOR[g]}_protein"))
        rxn("GFP_transcription", [], ["GFP"], promoter("X_protein"))            # the SBML makes GFP here, not GFP_mRNA (see the module's docstring)


class Observables_Elowitz_Nature2000(PyAntiGenModule):
    """PEtab's one observable, on its log10 scale."""

    def build(self):
        self.add_rule(f"fluorescence := log10(background + GFP_{COMP} * scale)")
