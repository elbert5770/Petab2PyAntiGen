"""An infection that worsens through three stages and is treated, with behaviour that changes as it spreads (Rahman et al., Math Biosci 2016).

A susceptible population is recruited at a constant rate and infected at the force of infection; an infected person is in one of three stages (normal,
moderate, weak) that worsen in that order, and can be treated, which puts them in the treated state of the same stage; the treated improve back through
the stages. Every state dies at its own rate:

    -> S                                    recruitment
    S -> I_normal                           infection, force_of_infection * S
    I_normal -> I_moderate -> I_weak        worsening
    I_<stage> -> T_<stage>                  treatment
    T_weak -> T_moderate -> T_normal        improvement
    S, I_<stage>, T_<stage> -> .            death

The force of infection is the transmission-weighted share of the infectious in the whole population, damped by the behavioural change that the number of
people with the disease brings (``exp(-behavioural_change_rate * (I + T))``). The transmission rates of the normal and the weak stage are fitted as multiples
of the moderate one (``..._relative``), and the treated transmit at ``treated_transmission_relative`` (0.04) of the moderate rate, as rules. ``percent`` (100)
turns PEtab's prevalence, the share of the population that has the disease, into a percentage. The SBML's ``prevalence`` rule is the observable here.

There is one compartment of size one, so a species in a rule is its number as it is in a rate law.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "C1"
STAGES = ("normal", "moderate", "weak")


def sp(name):
    return f"{name}_{COMP}"


def infected(stage):
    return sp(f"infected_{stage}")


def treated(stage):
    return sp(f"treated_{stage}")


class InfectionStages_Rahman_MBS2016(PyAntiGenModule):
    """The 16 reactions and the rules of the force of infection."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{s}]" for s in reactants), " + ".join(f"[{s}]" for s in products), "custom", rate)

        S = sp("susceptible")
        rxn("recruitment", [], [S], "recruitment_rate")
        rxn("infection", [S], [infected("normal")], f"force_of_infection * {S}")
        for a, b in zip(STAGES, STAGES[1:]):                                        # normal -> moderate -> weak
            rxn(f"worsening_{a}", [infected(a)], [infected(b)], f"infected_{a}_worsen_rate * {infected(a)}")
        for a, b in zip(STAGES[::-1], STAGES[::-1][1:]):                            # weak -> moderate -> normal
            rxn(f"improvement_{a}", [treated(a)], [treated(b)], f"treated_{a}_improve_rate * {treated(a)}")
        for stage in STAGES:
            rxn(f"treatment_{stage}", [infected(stage)], [treated(stage)], f"infected_{stage}_treatment_rate * {infected(stage)}")
        for state in [S] + [infected(s) for s in STAGES] + [treated(s) for s in STAGES]:
            rxn(f"death_{state.removesuffix('_' + COMP)}", [state], [], f"{state.removesuffix('_' + COMP)}_death_rate * {state}")

        # the force of infection and the transmission rates
        everyone = " + ".join([S] + [infected(s) for s in STAGES] + [treated(s) for s in STAGES])
        diseased = " + ".join([infected(s) for s in STAGES] + [treated(s) for s in STAGES])
        transmitted = " + ".join([f"infected_{s}_transmission_rate * {infected(s)}" for s in STAGES]
                                 + ["treated_transmission_rate * (" + " + ".join(treated(s) for s in STAGES) + ")"])
        self.add_rule(f"force_of_infection := (({transmitted}) / ({everyone})) * exp(-1 * behavioural_change_rate * ({diseased}))")
        for stage in ("normal", "weak"):
            self.add_rule(f"infected_{stage}_transmission_rate := infected_{stage}_transmission_rate_relative * infected_moderate_transmission_rate")
        self.add_rule("treated_transmission_rate := treated_transmission_relative * infected_moderate_transmission_rate")


class Observables_Rahman_MBS2016(PyAntiGenModule):
    """PEtab's one observable: the prevalence, the percentage of the population that has the disease."""

    def build(self):
        everyone = " + ".join([sp("susceptible")] + [infected(s) for s in STAGES] + [treated(s) for s in STAGES])
        self.add_rule(f"observable_prevalence := (1 - {sp('susceptible')} / ({everyone})) * percent")
