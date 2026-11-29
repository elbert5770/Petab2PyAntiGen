"""cAMP signalling to the PKA regulatory subunit RII in sensory neurons (Isensee et al., J Cell Biol 2018).

Forskolin makes adenylyl cyclase (AC) produce cAMP; cAMP binds the phosphorylated regulatory subunit dimer of PKA (RIIp_C_2, still holding its catalytic subunits)
and, with it, frees the catalytic subunit (Csub), which phosphorylates RII again; IBMX blocks the phosphodiesterase (PDE) that degrades cAMP, H89 blocks Csub, and
four cAMP analogues (Sp8-Br-cAMPS-AM, an agonist; Rp-cAMPS-pAB, Rp8-Br-cAMPS-pAB, Rp8-pCPT-cAMPS-pAB, antagonists) compete for the same site:

    AC <-> AC_Fsk -> cAMP                                  forskolin binding and cAMP synthesis (AC_Fsk makes xi_AC_cAMP_Fsk times more)
    cAMP -> 0                                              degradation by PDE, slowed by IBMX (its own species, driven by the medium's IBMXex)
    RII_C_2 <-> Csub + RII_2, RIIp_C_2 <-> Csub + RIIp_2   the holoenzyme and its subunits (the phosphorylated form dissociates with xi factors)
    RII_2 -> RIIp_2, RII_C_2 <-> RIIp_C_2                  phosphorylation by Csub
    RIIp_C_2 <-> RIIp_cAMP_C_2 -> RIIp_cAMP_2 -> RIIp_2     cAMP binding, release of Csub, loss of cAMP
    RIIp_C_2 <-> RIIp_<analogue>_C_2                       an analogue in place of cAMP (Sp8-Br-cAMPS also releases Csub)
    Csub <-> Csub_H89                                      the inhibitor

Each analogue's concentration inside the cell relaxes to the one in the medium (``relax_...``); the medium's concentrations (Fsk, IBMXex, H89,
Sp8_Br_cAMPS_AM, Rp8_Br_cAMPS_pAB, Rp8_pCPT_cAMPS_pAB, Rp_cAMPS_pAB) are plain parameters that an event sets after the pre-equilibration
(Modules/Events.py): PEtab's ``piecewise(0, time - t0 < 0, 1)`` is that switch.

What PEtab's SBML has and this model does not (``test_what_the_conversion_relies_on_in_the_model``): the phosphorylated adenylyl cyclase (pAC, pAC_Fsk) and the
phosphorylated PDE (pPDE) with their eight reactions, because their rate constants kp_AC, kdp_AC, kf_PDE_Csub and KD_PDE_Csub are 0 and the species start at 0; and 4-ABnOH,
a condition column (``fourABnOH_level``) that no rate law or observable reads. All three compartments have volume 1 and only ``cyt`` has species.

PEtab's three observables are a background plus a scaled sum of species (the fraction of RII phosphorylated and of Csub released, seen by two microscopes and one
western blot); the microscope data of each experiment has its own scale ``s_pRII_<dataset>``, so each is one rule here (4 for pRII, 1 for Calpha, 1 western blot), and each
has the rule ``noise_<observable>`` for its sigma, which depends on parameters only (the fitted ``rho_...``).
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"

# the medium's concentrations (inputs) and the analogues they drive inside the cell: (intracellular species, medium input, rate constant, xi factor)
RELAXATION = (
    ("Sp8_Br_cAMPS", "Sp8_Br_cAMPS_AM", "ki_Sp8_Br_cAMPS_AM", "xi_i_Sp8_Br_cAMPS_AM"),
    ("Rp8_Br_cAMPS", "Rp8_Br_cAMPS_pAB", "ki_Rp8_Br_cAMPS_pAB", "xi_i_Rp8_Br_cAMPS_pAB"),
    ("Rp8_pCPT_cAMPS", "Rp8_pCPT_cAMPS_pAB", "ki_Rp8_pCPT_cAMPS_pAB", "xi_i_Rp8_pCPT_cAMPS_pAB"),
    ("Rp_cAMPS", "Rp_cAMPS_pAB", "ki_Rp_cAMPS_pAB", "xi_i_Rp_cAMPS_pAB"),
)
INPUTS = ("Fsk", "IBMXex", "H89") + tuple(r[1] for r in RELAXATION)

# competitive binders of RIIp_C_2: (analogue, its xi factor for binding). Each has an xi_KD_<analogue> for the release as well.
ANALOGUES = ("Rp8_Br_cAMPS", "Rp8_pCPT_cAMPS", "Rp_cAMPS", "Sp8_Br_cAMPS")

# the datasets of the microscope measurement of pRII (each its own scale s_pRII_<dataset>), and the other two observables' scale parameters
PRII_DATASETS = ("JI09_150302_Drg345_343_CycNuc", "JI09_150330_Drg350_348_CycNuc", "JI09_150330_Drg353_351_CycNuc", "JI09_151102_Drg421_418_Age")
CALPHA_DATASET = "JI09_160201_Drg453_452_CycNuc"


def observable_ids():
    """The result columns that carry a measurement: pRII by microscope (4 datasets), pRII by western blot, Calpha by microscope."""
    return [f"pRII_Microscopy_{d}" for d in PRII_DATASETS] + ["pRII_Western", f"Calpha_Microscopy_{CALPHA_DATASET}"]


def noise_ids():
    return [f"noise_{o}" for o in observable_ids()]


def sp(name):
    return f"{name}_{COMP}"


class Pka_Isensee_JCB2018(PyAntiGenModule):
    """The 35 reactions."""

    def build(self):
        S = sp

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, [S(x) for x in reactants], [S(x) for x in products], "custom", f"V_Cyt * {rate}")

        # the analogues' concentrations (and IBMX's) relax to the medium's: net production -ki * (inside - xi * outside)
        for inside, outside, ki, xi in RELAXATION:
            rxn(f"relax_{inside}", [], [inside], f"-{ki} * ({S(inside)} - {outside} * {xi})")
        rxn("relax_IBMX", [], ["IBMX"], f"-ki_IBMX * ({S('IBMX')} - IBMXex)")

        # forskolin on adenylyl cyclase, and cAMP made by it
        rxn("AC_Fsk_on", ["AC"], ["AC_Fsk"], f"{S('AC')} * Fsk * kf_Fsk")
        rxn("AC_Fsk_off", ["AC_Fsk"], ["AC"], f"{S('AC_Fsk')} * KD_Fsk * kf_Fsk")
        rxn("cAMP_synthesis", [], ["cAMP"], f"ks_AC_cAMP * {S('AC')}")
        rxn("cAMP_synthesis_Fsk", [], ["cAMP"], f"ks_AC_cAMP * xi_AC_cAMP_Fsk * {S('AC_Fsk')}")
        # PDE degrades cAMP, less so with IBMX; the same inhibition applies to the bound forms. Its amount never changes here (the phosphorylation that would
        # change it is off), so it is a parameter, PDE = 1.
        pde = f"KD_IBMX * PDE / ({S('IBMX')} + KD_IBMX)"
        rxn("cAMP_degradation", ["cAMP"], [], f"{S('cAMP')} * kdeg_cAMP_free * {pde}")

        # the holoenzyme and its subunits
        rxn("RII_C_2_dissociation", ["RII_C_2"], ["Csub", "RII_2"], f"{S('RII_C_2')} * kf_RII_C_2__RII_2")
        rxn("RII_C_2_association", ["Csub", "RII_2"], ["RII_C_2"], f"{S('Csub')} * {S('RII_2')} * kf_RII_2__RII_C_2")
        rxn("RIIp_C_2_dissociation", ["RIIp_C_2"], ["Csub", "RIIp_2"], f"{S('RIIp_C_2')} * kf_RII_C_2__RII_2 * xi_kf_RII_C_2__RII_2")
        rxn("RIIp_C_2_association", ["Csub", "RIIp_2"], ["RIIp_C_2"], f"{S('Csub')} * {S('RIIp_2')} * kf_RII_2__RII_C_2 * xi_kf_RII_2__RII_C_2")
        rxn("RIIp_2_dephosphorylation", ["RIIp_2"], ["RII_2"], f"{S('RIIp_2')} * kf_RIIp_2__RII_2")
        rxn("RII_C_2_phosphorylation", ["RII_C_2"], ["RIIp_C_2"], f"{S('RII_C_2')} * kf_RII_C_2__RIIp_C_2")
        rxn("RIIp_C_2_dephosphorylation", ["RIIp_C_2"], ["RII_C_2"], f"{S('RIIp_C_2')} * kf_RIIp_C_2__RII_C_2")

        # cAMP on the phosphorylated holoenzyme, its release (and degradation, which IBMX slows), the loss of Csub
        rxn("RIIp_C_2_cAMP_on", ["RIIp_C_2"], ["RIIp_cAMP_C_2"], f"{S('RIIp_C_2')} * {S('cAMP')} * kf_cAMP")
        rxn("RIIp_C_2_cAMP_off", ["RIIp_cAMP_C_2"], ["RIIp_C_2"], f"KD_cAMP * {S('RIIp_cAMP_C_2')} * kf_cAMP")
        rxn("RIIp_C_2_cAMP_degradation", ["RIIp_cAMP_C_2"], ["RIIp_C_2"], f"{S('RIIp_cAMP_C_2')} * kdeg_cAMP * {pde}")
        rxn("RIIp_cAMP_C_2_dissociation", ["RIIp_cAMP_C_2"], ["Csub", "RIIp_cAMP_2"], f"{S('RIIp_cAMP_C_2')} * kf_RIIp_cAMP_C_2__RIIp_2")
        rxn("RIIp_cAMP_2_off", ["RIIp_cAMP_2"], ["RIIp_2"], f"KD_cAMP * {S('RIIp_cAMP_2')} * kf_cAMP")
        rxn("RIIp_cAMP_2_degradation", ["RIIp_cAMP_2"], ["RIIp_2"], f"{S('RIIp_cAMP_2')} * kdeg_cAMP * {pde}")

        # the four analogues: on and off the holoenzyme (the agonist Sp8-Br-cAMPS also releases Csub and then leaves the free dimer)
        for a in ANALOGUES:
            c = f"RIIp_{a}_C_2"
            rxn(f"RIIp_C_2_{a}_on", ["RIIp_C_2"], [c], f"{S('RIIp_C_2')} * {S(a)} * kf_cAMP * xi_b_{a}")
            rxn(f"RIIp_C_2_{a}_off", [c], ["RIIp_C_2"], f"KD_cAMP * {S(c)} * kf_cAMP * xi_b_{a} * xi_KD_{a}")
        rxn("RIIp_Sp8_Br_cAMPS_C_2_dissociation", ["RIIp_Sp8_Br_cAMPS_C_2"], ["Csub", "RIIp_Sp8_Br_cAMPS_2"],
            f"{S('RIIp_Sp8_Br_cAMPS_C_2')} * kf_RIIp_cAMP_C_2__RIIp_2")
        rxn("RIIp_Sp8_Br_cAMPS_2_off", ["RIIp_Sp8_Br_cAMPS_2"], ["RIIp_2"],
            f"KD_cAMP * {S('RIIp_Sp8_Br_cAMPS_2')} * kf_cAMP * xi_b_Sp8_Br_cAMPS * xi_KD_Sp8_Br_cAMPS")

        # H89 on the catalytic subunit
        rxn("Csub_H89_on", ["Csub"], ["Csub_H89"], f"{S('Csub')} * H89 * kf_H89")
        rxn("Csub_H89_off", ["Csub_H89"], ["Csub"], f"{S('Csub_H89')} * KD_H89 * kf_H89")


def _open_fraction(S):
    """Csub-free holoenzymes count as open by the fraction ``rel_open``, the cAMP and agonist bound ones by ``rel_open - xi_rel_open * (rel_open - 1)``."""
    bound = f"({S('RIIp_cAMP_C_2')} + {S('RIIp_Sp8_Br_cAMPS_C_2')}) * (rel_open - xi_rel_open * (rel_open - 1))"
    holo = f"rel_open * ({S('RIIp_C_2')} + {S('RIIp_Rp_cAMPS_C_2')} + {S('RIIp_Rp8_Br_cAMPS_C_2')} + {S('RIIp_Rp8_pCPT_cAMPS_C_2')})"
    return holo, bound


class Observables_Isensee_JCB2018(PyAntiGenModule):
    """PEtab's observables, one per dataset and measured quantity, and the sigma of each."""

    def build(self):
        S = sp
        holo, bound = _open_fraction(S)
        pr = (f"2 * {S('RIIp_2')} + 2 * {S('RIIp_cAMP_2')} + 2 * {S('RIIp_Sp8_Br_cAMPS_2')} + 2 * {holo} + 2 * {bound}")
        self.add_rule(f"signal_pRII_Microscopy := b_pRII_global + s_pRII_global * ({pr})")
        for d in PRII_DATASETS:
            self.add_rule(f"pRII_Microscopy_{d} := s_pRII_{d} * signal_pRII_Microscopy")
            self.add_rule(f"noise_pRII_Microscopy_{d} := s_pRII_{d} * s_pRII_global * rho_pRII_Microscopy")
        western = " + ".join(S(x) for x in ("RIIp_2", "RIIp_C_2", "RIIp_cAMP_2", "RIIp_cAMP_C_2", "RIIp_Rp_cAMPS_C_2", "RIIp_Sp8_Br_cAMPS_2",
                                            "RIIp_Rp8_Br_cAMPS_C_2", "RIIp_Sp8_Br_cAMPS_C_2", "RIIp_Rp8_pCPT_cAMPS_C_2"))
        self.add_rule(f"pRII_Western := s_pRII_Western * 2 * ({western})")
        self.add_rule("noise_pRII_Western := s_pRII_Western * rho_pRII_Western")
        calpha = f"2 * {S('Csub')} + 2 * {S('Csub_H89')} + 2 * {holo} + 2 * {bound}"
        self.add_rule(f"Calpha_Microscopy_{CALPHA_DATASET} := s_Calpha_{CALPHA_DATASET} * (b_Calpha_global + s_Calpha_global * ({calpha}))")
        self.add_rule(f"noise_Calpha_Microscopy_{CALPHA_DATASET} := s_Calpha_global * rho_Calpha_Microscopy")
