"""A susceptible-infected-recovered model of the first weeks of COVID-19 in California and New York (Bertozzi et al., PNAS 2020; PEtab id Bertozzi_PNAS2020).

Three amounts in one compartment of volume 1 and two reactions:

    S + I -> 2 I     beta_N * I * S             infection, mass action with beta_N = R0_ * gamma_ / N_ (a rule: the basic reproduction number times the recovery rate over the population)
    I -> R           gamma_ * I                 recovery

The state is a condition: ``N_`` (the population: 39.56 million in California, 19.54 million in New York), ``I0_`` (the initially infected: S starts at ``N_ - I0_``), ``R0_`` and ``gamma_`` are the model
parameters that PEtab's conditions table sets, the last three to estimated parameters of the state (``I0_CA``, ``R0_NY``, ...); the project's conditions table keeps the names and the hooks set the
values (see ``Update_parameters.py``). PEtab's two observables are the infected, ``y_I_CA`` and ``y_I_NY`` (the same species, each in its own condition), with a standard deviation that is an
estimated parameter of the state (``sd_I_CA``, ``sd_I_NY``): the engine profiles it.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Compartment"
STATES = ("CA", "NY")


def observable_ids():
    return [f"y_I_{s}" for s in STATES]


class Sir_Bertozzi_PNAS2020(PyAntiGenModule):
    """The two reactions of the SBML and the rule for the infection rate."""

    def build(self):
        S, I, R = (f"{x}__{COMP}" for x in ("S", "I", "R"))
        self.add_reaction("infection", [S, I], [I, I], "custom", f"V_{COMP} * (beta_N * {I} * {S})")
        self.add_reaction("recovery", [I], [R], "custom", f"V_{COMP} * (gamma_ * {I})")
        self.add_rule("beta_N := R0_ * gamma_ / N_")


class Observables_Bertozzi_PNAS2020(PyAntiGenModule):
    """PEtab's two observables: the infected, in California and in New York."""

    def build(self):
        for state in STATES:
            self.add_rule(f"y_I_{state} := I__{COMP}")
