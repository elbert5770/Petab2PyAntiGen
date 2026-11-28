"""COVID-19 in the interior of the State of Sao Paulo (Oliveira et al., Nat Commun 2021): a compartmental model with hospital and ICU stages.

Susceptible people are infected at ``beta`` by the symptomatic and, at ``delta_`` of that, the asymptomatic; the exposed become symptomatic or not; the
symptomatic recover or go to hospital or ICU; hospital and ICU patients move between the two, recover or die:

    Susceptible -> Exposed                                      beta * S * (Symptomatic + delta_ * Asymptomatic) / population
    Exposed -> Asymptomatic | Symptomatic                       kappa * (1 - p_symp_rate) | kappa * p_symp_rate
    Asymptomatic -> Recovered
    Symptomatic -> Recovered | Hospital | ICU
    Hospital -> Recovered | ICU | Deaths,   ICU -> Hospital | Deaths

The transitions are one table (``TRANSITIONS``) and one loop. ``beta`` is a rule of time: ``beta_0`` before the first intervention at ``t_1`` and ``beta_1``
after it (the SBML has a second switch at ``t_2`` to ``beta_2``, but the only condition sets ``beta_2_multiplier`` to 0, which makes both branches
``beta_1``: ``t_2`` and ``beta_2``, both estimated by PEtab, change nothing and are not in the model; ``tests/test_oliveira.py`` checks the fact).
The cumulative cases are the symptomatic cases ever: the SBML integrates them with a rate rule on a boundary species, here a species with a source reaction
(the same ODE). The initial numbers of exposed, asymptomatic and symptomatic are fitted fractions of the population (initial assignments).

There is one compartment of size one, so a species in a rule is its number as it is in a rate law.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Interior"

# (source, destination, rate constant expression): the flux is that expression times the number of people in the source
TRANSITIONS = (
    ("Exposed", "Asymptomatic", "exposed_to_asymptomatic"),
    ("Exposed", "Symptomatic", "exposed_to_symptomatic"),
    ("Asymptomatic", "Recovered", "gamma_a"),
    ("Symptomatic", "Recovered", "symptomatic_to_recovered"),
    ("Symptomatic", "Hospital", "symptomatic_to_hospitalized"),
    ("Symptomatic", "ICU", "symptomatic_to_icu"),
    ("Hospital", "Recovered", "hospitalized_to_recovered"),
    ("Hospital", "ICU", "hospitalized_to_icu"),
    ("Hospital", "Deaths", "hospitalized_to_deaths"),
    ("ICU", "Hospital", "gamma_u * ((1 - mu_u) + omega_u * mu_u)"),
    ("ICU", "Deaths", "icu_to_deaths"),
)


def sp(name):
    return f"{name}_{COMP}"


class CovidSeir_Oliveira_NatCommun2021(PyAntiGenModule):
    """The 13 reactions and the rules of the rates."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{sp(s)}]" for s in reactants), " + ".join(f"[{sp(s)}]" for s in products), "custom", rate)

        rxn("Susceptible_to_Exposed", ["Susceptible"], ["Exposed"],
            f"beta * {sp('Susceptible')} * ({sp('Symptomatic')} + delta_ * {sp('Asymptomatic')}) / population")
        for src, dst, rate in TRANSITIONS:
            rxn(f"{src}_to_{dst}", [src], [dst], f"({rate}) * {sp(src)}")
        rxn("Symptomatic_cases", [], ["Cumulative_cases"], f"exposed_to_symptomatic * {sp('Exposed')}")      # new symptomatic cases, counted

        # the rates that PEtab states as rules of the others
        self.add_rule("exposed_to_symptomatic := kappa * p_symp_rate")
        self.add_rule("exposed_to_asymptomatic := kappa * (1 - p_symp_rate)")
        self.add_rule("symptomatic_to_recovered := (1 - h_hosp_rate) * gamma_s")
        self.add_rule("symptomatic_to_hospitalized := h_hosp_rate * xi * gamma_s")
        self.add_rule("symptomatic_to_icu := h_hosp_rate * (1 - xi) * gamma_s")
        self.add_rule("hospitalized_to_recovered := (1 - omega_h) * (1 - mu_h) * gamma_h")
        self.add_rule("hospitalized_to_icu := omega_h * gamma_h")
        self.add_rule("hospitalized_to_deaths := (1 - omega_h) * mu_h * gamma_h")
        self.add_rule("icu_to_deaths := (1 - omega_u) * mu_u * gamma_u")
        # transmission: beta_0 until the first intervention, beta_1 after it
        self.add_rule("beta := piecewise(beta_0, time < t_1, beta_1)")


class Observables_Oliveira_NatCommun2021(PyAntiGenModule):
    """PEtab's two observables: the deaths and the symptomatic cases so far."""

    def build(self):
        self.add_rule(f"cumulative_deaths := {sp('Deaths')}")
        self.add_rule(f"cumulative_cases := {sp('Cumulative_cases')}")
