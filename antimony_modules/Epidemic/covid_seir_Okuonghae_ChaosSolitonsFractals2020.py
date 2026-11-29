"""COVID-19 in Lagos (Okuonghae and Omame, Chaos Solitons Fractals 2020): susceptible, exposed, asymptomatic and symptomatic people, detected cases, recovered and dead.

Susceptible people are infected at the force of infection ``lam``; the exposed become symptomatic or asymptomatic; both kinds are detected, recover, and the
symptomatic die; the detected recover or die:

    Susceptible -> Exposed                                  lam * S,  lam = transmission * (alpha * Asymptomatic + Symptomatic) / (N - Detected)
    Exposed -> Symptomatic | Asymptomatic                   sigma * (1 - nu) | sigma * nu
    Symptomatic | Asymptomatic -> Detected (+ the count)    psi | theta; every detection also counts one in ``detected_cumulative``
    Symptomatic -> Recovered | Deceased                     gamma_0 | d_0
    Asymptomatic -> Recovered                               gamma_a
    Detected -> Recovered | Deceased                        gamma_i | d_D

The transitions are one table and one loop. ``N`` is a rule (the sum of every state but the dead and the count). The SBML's force of infection also carries the
factors ``(1 - eps) * (1 - delta)`` for interventions; the only condition sets both to 0, so the factor is 1 and they are not in the model
(``tests/test_okuonghae.py`` checks the condition). The initial exposed, asymptomatic and symptomatic are fitted numbers. PEtab's two observables are the
detected cases (active) and their cumulative count.

There is one compartment of size one, so a species in a rule is its number as it is in a rate law.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Lagos"

# (source, products, rate constant expression): the flux is that expression times the number of people in the source
TRANSITIONS = (
    ("exposed", ("symptomatic",), "sigma * (1 - nu)"),
    ("exposed", ("asymptomatic",), "sigma * nu"),
    ("symptomatic", ("detected", "detected_cumulative"), "psi"),
    ("asymptomatic", ("detected", "detected_cumulative"), "theta"),
    ("symptomatic", ("recovered",), "gamma_0"),
    ("asymptomatic", ("recovered",), "gamma_a"),
    ("detected", ("recovered",), "gamma_i"),
    ("symptomatic", ("deceased",), "d_0"),
    ("detected", ("deceased",), "d_D"),
)
# the states that are people in the population N (the dead and the count of detections are not)
POPULATION = ("susceptible", "exposed", "asymptomatic", "symptomatic", "detected", "recovered")


def sp(name):
    return f"{name}_{COMP}"


class CovidSeir_Okuonghae_ChaosSolitonsFractals2020(PyAntiGenModule):
    """The ten reactions and the rules of the force of infection."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{sp(s)}]" for s in reactants), " + ".join(f"[{sp(s)}]" for s in products), "custom", rate)

        rxn("susceptible_to_exposed", ["susceptible"], ["exposed"], f"lam * {sp('susceptible')}")
        for src, dst, rate in TRANSITIONS:
            rxn(f"{src}_to_{'_and_'.join(dst)}", [src], list(dst), f"({rate}) * {sp(src)}")

        self.add_rule("total_pop := " + " + ".join(sp(s) for s in POPULATION))
        self.add_rule(f"lam := transmission_rate_effective * (alpha * {sp('asymptomatic')} + {sp('symptomatic')}) / (total_pop - {sp('detected')})")


class Observables_Okuonghae_ChaosSolitonsFractals2020(PyAntiGenModule):
    """PEtab's two observables: the cumulative detected cases and the active (currently detected) ones."""

    def build(self):
        self.add_rule(f"observable_Cumulative := {sp('detected_cumulative')}")
        self.add_rule(f"observable_ActiveCases := {sp('detected')}")
