"""Tumour growth under an oncolytic virus (Liu et al., IFAC-PapersOnLine 2025).

Uninfected tumour cells ``U`` grow logistically (rate ``rho``, capacity ``kappa``, shared with the infected cells) and are infected by free virus ``V`` at ``psi``.
An infected cell passes through five stages (``I_1`` ... ``I_5``) at ``phi`` and the last one lyses at ``alpha``, releasing ``beta`` virions; virus is lost
at ``delta`` and by infecting:

    -> X                          logistic growth of every tumour cell X in {U, I_1 ... I_5}: rho * X * (1 - N / kappa), N the tumour's cells
    U + V -> I_1                  infection, psi * V * U (one virion is used up)
    I_k -> I_(k+1)                phi * I_k, k = 1 ... 4
    I_5 -> .                      lysis, alpha * I_5
    -> V                          the virions the lysis releases, beta * alpha * I_5
    V -> .                        loss of virus, delta * V

The SBML writes these seven differential equations as rate rules on seven parameters with no species and no reactions; here they are the reactions above (the
same equations: the growth, infection and lysis terms of each equation are one reaction each). It also has an event that sets ``U`` to zero when it falls below
1e-8 (``U_extinction``): ``Modules/Events.py``. The virus is called ``Virus``: ``V_Tumor`` is the compartment's volume. The condition sets the virus the tumour
starts with (``u_2``: 1e9 for the virus-treated mice, 0 for the controls); the tumour starts at the size the logistic curve has after one unit of time from
``U_ref`` (400): an initial assignment of two fitted parameters (``kappa``, ``rho``).

PEtab's one observable is the number of tumour cells, and its noise is ``sigma = sqrt(sigma_a^2 + (sigma_b * y)^2)`` with both estimated: the rule
``sigma_tumor_num`` below, which the loss reads as the sigma of every point (``noise_variable``).

There is one compartment of size one, so a species in a rule is its number as it is in a rate law.
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Tumor"
STAGES = ("I_1", "I_2", "I_3", "I_4", "I_5")


def sp(name):
    return f"{name}_{COMP}"


class OncolyticVirus_Liu_IFACPapersOnLine2025(PyAntiGenModule):
    """The reactions of the seven equations."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{sp(s)}]" for s in reactants), " + ".join(f"[{sp(s)}]" for s in products), "custom", rate)

        cells = ["U", *STAGES]
        n = " + ".join(sp(c) for c in cells)
        for c in cells:
            rxn(f"growth_{c}", [], [c], f"rho * {sp(c)} * (1 - ({n}) / kappa)")
        rxn("infection", ["U", "Virus"], ["I_1"], f"psi * {sp('Virus')} * {sp('U')}")
        for a, b in zip(STAGES, STAGES[1:]):
            rxn(f"progression_{a}", [a], [b], f"phi * {sp(a)}")
        rxn("lysis", ["I_5"], [], f"alpha * {sp('I_5')}")
        rxn("virus_release", [], ["Virus"], f"beta * alpha * {sp('I_5')}")
        rxn("virus_loss", ["Virus"], [], f"delta * {sp('Virus')}")


class Observables_Liu_IFACPapersOnLine2025(PyAntiGenModule):
    """PEtab's observable, the tumour's cells, and its noise."""

    def build(self):
        self.add_rule("tumor_num := " + " + ".join(sp(c) for c in ("U", *STAGES)))
        self.add_rule("sigma_tumor_num := sqrt(sigma_a^2 + (sigma_b * tumor_num)^2)")
