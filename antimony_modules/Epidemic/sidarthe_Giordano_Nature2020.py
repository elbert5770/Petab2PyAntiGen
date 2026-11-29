"""SIDARTHE: the COVID-19 epidemic in Italy and the effect of lockdown (Giordano et al., Nature Medicine 2020; PEtab id Giordano_Nature2020).

Eight compartments of the population (as fractions of it) and two counters:

    Susceptible -> Infected                    contact with infected (alpha), diagnosed (beta), ailing (gamma_) and recognized (delta) people
    Infected    -> Diagnosed (epsilon)         diagnosed, isolated at home;  -> Ailing (zeta) -> ...;  -> Healed (lam)
    Diagnosed   -> Recognized (eta)            has symptoms;                 -> Healed (rho)
    Ailing      -> Recognized (theta)          symptomatic, undiagnosed;     -> Threatened (mu);  -> Healed (kappa)
    Recognized  -> Threatened (nu)             life-threatening symptoms;    -> Healed (xi)
    Threatened  -> Extinct (tau)               dead;                         -> Healed (sigma)

``CumulativeDiagnosed`` counts everybody who enters Diagnosed, Recognized or Threatened from Infected or Ailing, ``DiagnosedHealed`` the diagnosed who heal. The thirteen rate
constants that the lockdown measures change are piecewise constants of time (days 4, 12, 22, 28 and 38 are the dates of the measures): each is an assignment rule
``alpha := piecewise(alpha_0, time <= t_4, alpha_4, time <= t_22, alpha_22, time <= t_28, alpha_28)`` that the engine resolves as time discontinuities (no event is
written by hand). PEtab's SBML continues with a last value for day 50 on (``alpha_50`` ... ``sigma_50``, set by the five prediction conditions); the data end at day 45,
so those pieces never act, are not here, and the conditions that differ only in them (pred2 ... pred5) have no measurements
(``test_what_the_conversion_relies_on_in_the_model``). ``initialTimeManual`` is 0 in the SBML and nothing sets it.

PEtab's seven observables are species or sums of them; their noise is one fitted sigma each (``sd_<observable>``), profiled out by the engine.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Italy"

# the dates of the measures (days) as parameters t_<day>
SWITCHES = (4, 12, 22, 28, 38)

# each time-dependent rate constant: the values it takes from day 0 on, as (parameter, last day it holds). The last one holds to day 50.
PIECES = {
    "alpha":   (("alpha_0", 4), ("alpha_4", 22), ("alpha_22", 28), ("alpha_28", None)),
    "beta":    (("beta_0", 4), ("beta_4", 22), ("beta_22", None)),
    "gamma_":  (("gamma_0", 4), ("gamma_4", 22), ("gamma_22", 28), ("gamma_28", None)),
    "delta":   (("delta_0", 4), ("delta_4", 22), ("delta_22", None)),
    "epsilon": (("epsilon_0", 12), ("epsilon_12", 38), ("epsilon_38", None)),
    "zeta":    (("zeta_0", 22), ("zeta_22", 38), ("zeta_38", None)),
    "eta":     (("eta_0", 22), ("eta_22", 38), ("eta_38", None)),
    "mu":      (("mu_0", 22), ("mu_22", None)),
    "nu":      (("nu_0", 22), ("nu_22", None)),
    "kappa":   (("kappa_0", 22), ("kappa_22", 38), ("kappa_38", None)),
    "rho":     (("rho_0", 22), ("rho_22", 38), ("rho_38", None)),
    "sigma":   (("sigma_0", 22), ("sigma_22", 38), ("sigma_38", None)),
    "xi":      (("xi_0", 22), ("xi_22", 38), ("xi_38", None)),
    "lam":     (("lam_0", 22), ("lam_22", None)),
}

# PEtab's observables and what each is
OBSERVABLES = {
    "observable_TotalCases": "CumulativeDiagnosed_Italy",
    "observable_Deaths": "Extinct_Italy",
    "observable_Recovered": "DiagnosedHealed_Italy",
    "observable_CurrentCases": "Diagnosed_Italy + Recognized_Italy + Threatened_Italy",
    "observable_DiagHome": "Diagnosed_Italy",
    "observable_Hospit": "Recognized_Italy",
    "observable_ICU": "Threatened_Italy",
}


def observable_ids():
    return list(OBSERVABLES)


class Sidarthe_Giordano_Nature2020(PyAntiGenModule):
    """The 13 reactions and the 14 piecewise rate constants."""

    def build(self):
        S = lambda x: f"{x}_{COMP}"                                                   # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_{COMP} * {rate}")

        rxn("Susceptible_to_Infected", ["Susceptible"], ["Infected"],
            f"{S('Susceptible')} * (alpha * {S('Infected')} + beta * {S('Diagnosed')} + gamma_ * {S('Ailing')} + delta * {S('Recognized')})")
        for name, src, dst, rate, counted in (
            ("Infected_to_Diagnosed", "Infected", "Diagnosed", "epsilon", ("CumulativeDiagnosed",)),
            ("Infected_to_Ailing", "Infected", "Ailing", "zeta", ()),
            ("Infected_to_Healed", "Infected", "Healed", "lam", ()),
            ("Diagnosed_to_Recognized", "Diagnosed", "Recognized", "eta", ()),
            ("Diagnosed_to_Healed", "Diagnosed", "Healed", "rho", ("DiagnosedHealed",)),
            ("Ailing_to_Recognised", "Ailing", "Recognized", "theta", ("CumulativeDiagnosed",)),
            ("Ailing_to_Healed", "Ailing", "Healed", "kappa", ()),
            ("Ailing_to_Threatened", "Ailing", "Threatened", "mu", ("CumulativeDiagnosed",)),
            ("Recognised_to_Threatened", "Recognized", "Threatened", "nu", ()),
            ("Recognised_to_Healed", "Recognized", "Healed", "xi", ("DiagnosedHealed",)),
            ("Threatened_to_Extinct", "Threatened", "Extinct", "tau", ()),
            ("Threatened_to_Healed", "Threatened", "Healed", "sigma", ("DiagnosedHealed",)),
        ):
            rxn(name, [src], [dst, *counted], f"{rate} * {S(src)}")

        for rate, pieces in PIECES.items():
            args = []
            for param, until in pieces:
                args += [param] + ([f"time <= t_{until}"] if until is not None else [])
            self.add_rule(f"{rate} := piecewise({', '.join(args)})")


class Observables_Giordano_Nature2020(PyAntiGenModule):
    """PEtab's seven observables, as the species they are (or the sum of species)."""

    def build(self):
        for name, expr in OBSERVABLES.items():
            self.add_rule(f"{name} := {expr}")
