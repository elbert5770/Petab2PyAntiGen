"""DNA damage response of cancer cells to doxorubicin, gemcitabine and SN-38 (Alkan et al., Sci Signal 2018; PEtab id Alkan_SciSignal2018).

A population of cells moves through the cell cycle (``Cells`` -> ``Cells_Cycle_S`` -> ``Cells_Cycle_G2`` -> two ``Cells``), is damaged by the three drugs (single-strand breaks in S phase from gemcitabine and
SN-38, double-strand breaks in G2 from doxorubicin, and SSB -> DSB), repairs the damage or dies (``Cells_Apo`` -> ``Cells_Apo1..4`` -> ``Cells_Dead``, and the doxorubicin route through
``Cells_Apo_ReOx``); dead cells give their room (``Space``) back. In S and in G2 phase the same signalling network of fractions (each protein is a fraction between 0 and 1, activated at a rate
times ``(1 - fraction)``) answers the damage: ATR, ATM and DNA-PK, Chk1 and Chk2, p53, p21 and Wip1 (mRNA and protein) and gammaH2AX. The 36 species are concentrations in one compartment of volume 1
(``Well``), the 96 reactions are the SBML's.

The three drug levels (``Dox_level``, ``Gem_level``, ``SN38_level``) are the numbers of a condition. The rate laws are written as in the SBML (species as concentrations) and every species name is
replaced by ``<species>_Well / V_Well`` below, so the module stays valid for any volume. PEtab's twelve observables are rules of the model (counts of cells, mRNA folds, and the scaled sums of the phospho-forms
of S and G2); their noise is a declared number per observable, so there is no noise rule.
"""
import re

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Well"

CELLS = ["Cells", "Cells_Cycle_S", "Cells_Cycle_G2", "Cells_SSBDamage_S", "Cells_DSBDamage_S", "Cells_DSBDamage_G2", "Cells_Apo", "Cells_Apo1", "Cells_Apo2", "Cells_Apo3", "Cells_Apo4",
         "Cells_Apo_ReOx"]
PHASES = ("S", "G2")
PROTEINS = ("pATR", "pChk1", "pATM", "pChk2", "pDNAPK", "pp53", "yH2AX")
RNA_PROTEINS = ("p21", "Wip1")                                          # an mRNA and a protein each, in both phases
SPECIES = ["Space", *CELLS, "Cells_Dead"] + [f"{p}_{ph}" for ph in PHASES for p in PROTEINS] + [f"{g}{kind}_{ph}" for ph in PHASES for g in RNA_PROTEINS for kind in ("_mRNA", "")]

# PEtab's observables (observables.tsv): the formula in the SBML's names, the scale parameter of the readout (None: no scale) and its offset.
OBSERVABLES = {
    "CellsCasp_count": ("Cells_Apo4 + Cells_Apo_ReOx", None, 0),
    "Cells_count": (" + ".join(CELLS), None, 0),
    "Wip1_mRNA_fold": ("Wip1_mRNA_G2 + Wip1_mRNA_S", "scale_wip1_mRNA_fold", 1),
    "p21_mRNA_fold": ("p21_mRNA_S + p21_mRNA_G2", "scale_p21_mRNA_fold", 1),
    "pATM_au": ("pATM_G2 + pATM_S", "scale_patm_au", 0),
    "pChk1_au": ("pChk1_G2 + pChk1_S", "scale_pchk1_au", 0),
    "pChk2_au": ("pChk2_S + pChk2_G2", "scale_pchk2_au", 0),
    "pDNAPK_au": ("pDNAPK_G2 + pDNAPK_S", "scale_pdnapk_au", 0),
    "pp53_au": ("pp53_S + pp53_G2", "scale_pp53_au", 0),
    "tp21_au": ("p21_S + p21_G2", "scale_tp21_au", 0),
    "tp53_au": ("pp53_S + pp53_G2", "scale_tp53_au", 0),
    "yH2AX_au": ("yH2AX_S + yH2AX_G2", "scale_yh2ax_au", 0),
}

_SPECIES_RE = re.compile(r"\b(" + "|".join(sorted(SPECIES, key=len, reverse=True)) + r")\b")


def observable_ids():
    return list(OBSERVABLES)


def conc(expression):
    """An expression in the SBML's species names -> the same with every species as its concentration, ``<species>_Well / V_Well``."""
    return _SPECIES_RE.sub(lambda m: f"({m.group(1)}_{COMP}/V_{COMP})", expression)


def flux(expression):
    """The rate of a reaction in amount per time from the SBML's rate law (concentration per time): times the volume."""
    return f"V_{COMP} * ({conc(expression)})"


def total(phase):
    """The cells that carry the signalling of a phase: all of them, the G2 cells counted twice in G2 and the S-phase cells not at all."""
    parts = [c for c in CELLS if not (phase == "G2" and c == "Cells_Cycle_S")]
    return " + ".join(("2 * " + c) if (phase == "G2" and c == "Cells_Cycle_G2") else c for c in parts)


# The two cycle transitions of the SBML (the rates that keep the initial S, G2 and G1 fractions at their ratio during growth): expressions of the fixed starting values.
N, G, S_ = "init_Cells", "init_Cells_Cycle_G2_rel", "init_Cells_Cycle_S_rel"
S_TO_G2 = (f"kt * ({G} - 1) * ({S_} - 1) * ({N} * {S_} + {N} * ({G} - 1) * ({S_} - 1) - 2 * {N} * {G} * ({S_} - 1)) / "
           f"({S_} * (2 * {N} * {S_} + {N} * ({G} - 1) * ({S_} - 1) - 2 * {N} * {G} * ({S_} - 1)))")
G2_TO_CELLS = (f"-({N} * kt * ({G} - 1) * ({S_} - 1) * ({N} * {S_} + {N} * ({G} - 1) * ({S_} - 1) - {N} * {G} * ({S_} - 1))) / "
               f"(({N}^2 * {G} * ({G} - 1) * ({S_} - 1)^2 - 2 * {N}^2 * {G}^2 * ({S_} - 1)^2) + 2 * {N}^2 * {G} * {S_} * ({S_} - 1))")
DOX_HILL = "(Dox_level^6 / (Dox_level^6 + k_dox_kd^6))"                 # doxorubicin's effect on the death rate
DOX_MRNA = "(p_mrna_exp_inh_dox * (Dox_level^6 / (Dox_level^6 + p_mrna_exp_inh_dox_kd^6)) + 1)"      # and its inhibition of the mRNA expression


def initial_amounts(values):
    """The SBML's initial assignments: ``Space``, and the cells split into G1 (``Cells``), S and G2 (the fixed fractions ``init_Cells_Cycle_*_rel``); ``values`` maps a parameter name to its value."""
    n, g, s, space = (values[k] for k in ("init_Cells", "init_Cells_Cycle_G2_rel", "init_Cells_Cycle_S_rel", "init_Space"))
    return {"Space": space, "Cells": n * (g - 1) * (s - 1), "Cells_Cycle_S": n * s, "Cells_Cycle_G2": -n * g * (s - 1)}


class DnaDamageResponse_Alkan_SciSignal2018(PyAntiGenModule):
    """The 96 reactions of the SBML: the cell cycle, the damage, the death and the signalling of S and of G2 phase."""

    def build(self):
        n = [0]

        def reaction(name, reactants, products, law, mass_action=None):
            """One reaction; ``law`` is the SBML's rate law, or ``mass_action`` a first-order rate constant (the rate is that constant times the one reactant)."""
            n[0] += 1
            sp = lambda items: [f"{c} {x}_{COMP}" if c != 1 else f"{x}_{COMP}" for c, x in items]      # noqa: E731
            if mass_action:
                self.add_reaction(f"R{n[0]}_{name}", sp(reactants), sp(products), "MA", mass_action)
            else:
                self.add_reaction(f"R{n[0]}_{name}", sp(reactants), sp(products), "custom", flux(law))

        # cell cycle
        reaction("enter_S", [(1, "Space"), (1, "Cells")], [(1, "Cells_Cycle_S")], "Cells * Space * kt / init_Space")
        reaction("S_to_G2", [(1, "Cells_Cycle_S")], [(1, "Cells_Cycle_G2")], f"Cells_Cycle_S * {S_TO_G2}")
        reaction("G2_to_Cells", [(1, "Cells_Cycle_G2")], [(2, "Cells")], f"Cells_Cycle_G2 * {G2_TO_CELLS}")
        # the delayed death by apoptosis, and the lysis of the dead cells that gives the space back
        for i, (a, b) in enumerate([("Cells_Apo", "Cells_Apo1"), ("Cells_Apo1", "Cells_Apo2"), ("Cells_Apo2", "Cells_Apo3"), ("Cells_Apo3", "Cells_Apo4")]):
            reaction(f"{a}_to_{b}", [(1, a)], [(1, b)], None, mass_action="k_death_delay")
        reaction("Apo4_to_Dead", [(1, "Cells_Apo4")], [(1, "Cells_Dead")], None, mass_action="k_death")
        # doxorubicin sends every living state to the re-oxidation route
        for c in CELLS[:-1]:
            reaction(f"{c}_dox_to_ReOx", [(1, c)], [(1, "Cells_Apo_ReOx")], f"{c} * k_dox_apo * {DOX_HILL}")
        reaction("ReOx_to_Dead", [(1, "Cells_Apo_ReOx")], [(1, "Cells_Dead")], None, mass_action="k_death_reox")
        reaction("Dead_to_Space", [(1, "Cells_Dead")], [(1, "Space")], None, mass_action="k_lyse")
        # damage by the three drugs, its conversion and repair
        reaction("gem_SSB", [(1, "Cells_Cycle_S")], [(1, "Cells_SSBDamage_S")], "Gem_level * Cells_Cycle_S * k_damage_gem_ssb")
        reaction("dox_DSB_G2", [(1, "Cells_Cycle_G2")], [(1, "Cells_DSBDamage_G2")], "Cells_Cycle_G2 * k_damage_dox_dsb * Dox_level")
        reaction("sn38_SSB", [(1, "Cells_Cycle_S")], [(1, "Cells_SSBDamage_S")], "SN38_level * Cells_Cycle_S * k_damage_sn38_ssb")
        reaction("SSB_to_DSB", [(1, "Cells_SSBDamage_S")], [(1, "Cells_DSBDamage_S")],
                 "Cells_SSBDamage_S * (k_ssb_to_dsb + k_ssb_to_dsb_sn38 * piecewise(1, SN38_level > 0, 0))")
        reaction("SSB_repair_S", [(1, "Cells_SSBDamage_S")], [(1, "Cells_Cycle_S")], "Cells_SSBDamage_S * k_rep_s * pATR_S")
        for ph in PHASES:
            reaction(f"DSB_repair_nhej_{ph}", [(1, f"Cells_DSBDamage_{ph}")], [(1, f"Cells_Cycle_{ph}")],
                     f"Cells_DSBDamage_{ph} * k_rep_nhej * pDNAPK_{ph} / (Cells_DSBDamage_{ph} + k_rep_nhej_sat)")
        reaction("DSB_repair_hr_G2", [(1, "Cells_DSBDamage_G2")], [(1, "Cells_Cycle_G2")], "Cells_DSBDamage_G2 * k_rep_hr * pATM_G2 * pATR_G2")
        # the damaged cells die: through p53, and through the checkpoint kinases
        reaction("SSB_apo_p53", [(1, "Cells_SSBDamage_S")], [(1, "Cells_Apo")], "Cells_SSBDamage_S * k_apo_ssb * pp53_S")
        reaction("DSB_apo_p53_S", [(1, "Cells_DSBDamage_S")], [(1, "Cells_Apo")], "Cells_DSBDamage_S * k_apo_dsb_s * pp53_S")
        reaction("DSB_apo_p53_G2", [(1, "Cells_DSBDamage_G2")], [(1, "Cells_Apo")], "Cells_DSBDamage_G2 * k_apo_dsb_g2 * pp53_G2")
        reaction("SSB_apo_chk1", [(1, "Cells_SSBDamage_S")], [(2, "Cells_Apo")], "Cells_SSBDamage_S * kt_apo / (k_cyc_arr_chk1 * pChk1_S + 1)")
        reaction("DSB_apo_chk1", [(1, "Cells_DSBDamage_S")], [(2, "Cells_Apo")], "Cells_DSBDamage_S * kt_apo / (k_cyc_arr_chk1 * pChk1_S + 1)")
        reaction("DSB_apo_chk2", [(1, "Cells_DSBDamage_G2")], [(2, "Cells_Apo")], "Cells_DSBDamage_G2 * kt_apo / (k_cyc_arr_chk2 * pChk2_G2 + 1)")

        # the signalling, in S and in G2 phase: every protein is a fraction that an activator raises at a rate times (1 - fraction) and that decays with a time constant of 24 h
        for ph in PHASES:
            tot = total(ph)
            p = {x: f"{x}_{ph}" for x in PROTEINS}

            def activate(x, activator, k, by_damage=False):
                law = f"Cells_DSBDamage_{ph}" if by_damage else activator
                reaction(f"{x}_act_{activator}" if not by_damage else f"{x}_act_DSB_{ph}", [], [(1, p[x])],
                         f"{law} * {k} * (1 - {p[x]})" + (f" / ({tot})" if by_damage else ""))

            def decay(x):
                reaction(f"{x}_decay_{ph}", [(1, p[x])], [], None, mass_action="r_decay")

            if ph == "S":
                reaction("pATR_act_SSB_S", [], [(1, p["pATR"])], f"Cells_SSBDamage_S * p_atr_act_ssb * (1 - {p['pATR']}) / ({tot})")
            activate("pATR", p["pATM"], "p_atr_act_atm")
            decay("pATR")
            activate("pChk1", p["pATR"], "p_chk1_act")
            decay("pChk1")
            reaction(f"pChk1_dea_Wip1_{ph}", [(1, p["pChk1"])], [], f"Wip1_{ph} * {p['pChk1']} * p_chk1_dea_wip1")
            activate("pATM", None, "p_atm_act_dsb", by_damage=True)
            decay("pATM")
            activate("pChk2", p["pATM"], "p_chk2_act")
            decay("pChk2")
            reaction(f"pChk2_dea_Wip1_{ph}", [(1, p["pChk2"])], [], f"Wip1_{ph} * {p['pChk2']} * p_chk2_dea_wip1")
            activate("pDNAPK", None, "p_dnapk_act", by_damage=True)
            decay("pDNAPK")
            reaction(f"pDNAPK_dea_Wip1_{ph}", [(1, p["pDNAPK"])], [], f"Wip1_{ph} * {p['pDNAPK']} * p_dnapk_dea_wip1")
            for kinase, k in (("pATR", "p_p53_act_atr"), ("pChk1", "p_p53_act_chk1"), ("pATM", "p_p53_act_atm"), ("pChk2", "p_p53_act_chk2")):
                reaction(f"pp53_act_{kinase}_{ph}", [], [(1, p["pp53"])], f"{p[kinase]} * {k} * (1 - {p['pp53']})")
            decay("pp53")
            for g, turn in (("p21", "p21"), ("Wip1", "wip1")):
                mrna, protein = f"{g}_mRNA_{ph}", f"{g}_{ph}"
                reaction(f"{g}_mRNA_synthesis_{ph}", [], [(1, mrna)], f"p_{turn}_mrna_turn * {p['pp53']} / {DOX_MRNA}")
                reaction(f"{g}_mRNA_decay_{ph}", [(1, mrna)], [], f"{mrna} * p_{turn}_mrna_turn")
                reaction(f"{g}_synthesis_{ph}", [], [(1, protein)], f"{mrna} * p_{turn}_turn")
                reaction(f"{g}_decay_{ph}", [(1, protein)], [], f"{protein} * p_{turn}_turn")
            for kinase, k in (("pATM", "p_h2ax_act_atm"), ("pATR", "p_h2ax_act_atr"), ("pDNAPK", "p_h2ax_act_dnapk")):
                reaction(f"yH2AX_act_{kinase}_{ph}", [], [(1, p["yH2AX"])], f"{p[kinase]} * {k} * (1 - {p['yH2AX']})")
            reaction(f"yH2AX_decay_{ph}", [(1, p["yH2AX"])], [], f"p_h2ax_dea * {p['yH2AX']}")


class Observables_Alkan_SciSignal2018(PyAntiGenModule):
    """PEtab's twelve observables (the formulas of observables.tsv, with the scale of a readout as a parameter)."""

    def build(self):
        for name, (formula, scale, offset) in OBSERVABLES.items():
            body = f"({conc(formula)})"
            body = f"{scale} * {body}" if scale else body
            self.add_rule(f"{name} := {body}" + (f" + {offset}" if offset else ""))
