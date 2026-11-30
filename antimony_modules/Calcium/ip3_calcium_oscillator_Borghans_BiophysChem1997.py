"""Calcium oscillations driven by IP3, with a feedback of calcium on its own release and on the breakdown of IP3 (Borghans, Dupont and Goldbeter, Biophys Chem 1997; PEtab id Borghans_BiophysChem1997).

Three variables in three compartments of volume 1 (the amounts are the concentrations the rates are written in):

    Z   calcium in the cytosol
    Y   calcium in the calcium-sensitive store (intravesicular)
    A   IP3 in the cytosol

and eight reactions:

    -> Z          v0 + beta * v1                               constant influx (leak plus the stimulus-dependent one)
    Z -> Y        Vm2 * Z^2 / (K2^2 + Z^2)                     pumping into the store
    Y -> Z        Vm3 * A^4 Y^2 Z^4 / ((A^4 + Ka^4)(Y^2 + Ky^2)(Z^4 + Kz^4))   release, activated by IP3 and by calcium (A and Z are modifiers; the SBML rate carries the
                                                               store's volume)
    Y -> Z        Kf * Y                                       leak from the store
    Z ->          K_par * Z                                    extrusion
    -> A          Vp * beta                                    stimulus-dependent IP3 synthesis
    A ->          Vd * A^2 Z^n / ((Kd^n + Z^n)(A^2 + Kp^2))    IP3 breakdown, activated by calcium (Z is a modifier)
    A ->          epsilon * A                                  linear IP3 breakdown

The initial amounts are three estimated parameters (``init_Z_state``, ``init_Y_state``, ``init_A_state``: initial assignments in ``_InitialConditions.csv``). PEtab's one observable is
``Ca = log10(offset + Z * scale)``, a rule of the model; the data file holds the log10 of the measurements and the noise is normal on that scale, one estimated sigma.
"""
from pyantigen.generate.module_base import PyAntiGenModule

CYT = "Cytosol"
VES = "Intravesicular"
Z, Y, A = f"Z_state_{CYT}", f"Y_state_{VES}", f"A_state_{CYT}"


def observable_ids():
    return ["Ca"]


class CalciumOscillator_Borghans_BiophysChem1997(PyAntiGenModule):
    """The 8 reactions of the SBML."""

    def build(self):
        def rxn(name, reactants, products, rate, volume):
            self.add_reaction(name, reactants, products, "custom", f"V_{volume} * ({rate})")

        rxn("Z_influx", [], [Z], "v0 + beta_par * v1", CYT)
        rxn("Z_pumped_into_store", [Z], [Y], f"Vm2 * {Z}^2 / (K2^2 + {Z}^2)", CYT)
        rxn("Y_released", [Y], [Z], f"Vm3 * {A}^4 * {Y}^2 * {Z}^4 / (({A}^4 + Ka^4) * ({Y}^2 + Ky^2) * ({Z}^4 + Kz^4))", VES)
        rxn("Y_leak", [Y], [Z], f"Kf * {Y}", VES)
        rxn("Z_extruded", [Z], [], f"K_par * {Z}", CYT)
        rxn("A_synthesis", [], [A], "Vp * beta_par", CYT)
        rxn("A_degraded_by_calcium", [A], [], f"Vd * {A}^2 * {Z}^n_par / ((Kd^n_par + {Z}^n_par) * ({A}^2 + Kp^2))", CYT)
        rxn("A_degraded", [A], [], f"epsilon_par * {A}", CYT)


class Observables_Borghans_BiophysChem1997(PyAntiGenModule):
    """PEtab's one observable: the log10 of the cytosolic calcium on a fitted scale and offset."""

    def build(self):
        self.add_rule(f"Ca := log10(offset + {Z} * scale)")
