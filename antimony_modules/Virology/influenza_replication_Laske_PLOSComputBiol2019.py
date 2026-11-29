"""Intracellular replication of an influenza A virus in an infected cell (Laske et al., PLoS Comput Biol 2019).

A virion attaches to the cell at a high- or a low-affinity site, is taken up into an endosome and fuses, releasing eight viral ribonucleoprotein complexes
(``Vp_cyt``) that enter the nucleus (``k_imp``). There the vRNPs transcribe eight mRNAs (``R_M1`` ... ``R_M8``, at a rate that falls with the segment's length)
and make cRNA (``R_C``), which a viral polymerase complex (``P_RdRp``, from PB1, PB2 and PA) and 71 nucleoproteins turn into a cRNP (``Cp``); the cRNP makes vRNA
(``R_V``), which the polymerase and nucleoprotein turn into a new vRNP. The mRNAs are translated into the viral proteins; the matrix protein M1 binds the vRNP
(``k_bind_M1``), which leaves the nucleus (NEP) and is packaged, with the other proteins, into a released virion (``V_rel``) at a rate saturating in each protein:

    attachment, dissociation and uptake      for the high- and low-affinity sites: one loop
    -> fusion (8 vRNPs) -> import            V_end -> 8 Vp_cyt -> Vp_nuc
    RNA, for R_C and R_V alike               synthesis by a template, degradation, binding of the polymerase, a complex with 71 NP, degradation
    mRNAs R_M1 ... R_M8                      synthesis by Vp_nuc (rate / segment length), degradation; proteins from them
    P_RdRp, M1 binding, export, release      the last steps

The SBML states some constants through aliases (``ModelValue_63 = k_att_Hi``) and rules over them (``k_dis_Hi := ModelValue_63 / ModelValue_114``): here the rules
read the constants themselves. Stoichiometries are the SBML's (71 NP, 8.5 M1, and a release that takes 8 vRNPs, 37 polymerases, 433 NP, 2932 M1, 157 NEP, 500 HA, 100 NA
and 40 M2). The compartment has size one; every species is a count per cell, so a species in a rule is its number as it is in a rate law.

PEtab's observables: the mRNA of segment 5, the total vRNA (plus an offset) and cRNA per segment, and the released virions, on a natural-log scale (the data are
stored as their logarithms); and the nuclear fraction of vRNPs (a percentage) plus an offset, measured at eight times, each as an observable of its own. Every
observable has a noise column ``noise_<id>``: the estimated standard deviation of its group, times a constant for the nuclear fractions
(``FRAC_NUC_SD``, PEtab's noise formulas), which the loss reads as the sigma of each point (``noise_variable``).
"""
from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cell"
AFFINITY = ("Hi", "Lo")
SEGMENT_LENGTHS = tuple(range(1, 9))                      # R_M1 ... R_M8 (their lengths are the parameters L1 ... L8)
# (mRNA, protein, the share of the mRNA's translation rate): segment 7 makes M1 and, spliced, M2; segment 8 makes NEP
PROTEINS = (("R_M2", "P_B1", ""), ("R_M1", "P_B2", ""), ("R_M3", "P_PA", ""), ("R_M4", "P_HA", ""), ("R_M5", "P_NP", ""), ("R_M6", "P_NA", ""),
            ("R_M7", "P_M1", " * (1 - F_Spl7)"), ("R_M7", "P_M2", " * F_Spl7"), ("R_M8", "P_NEP", " * F_Spl8"))
# what a released virion takes: (species, stoichiometry, the half-saturation constant rule)
RELEASE = (("Vp_cyt_M1", 8, None), ("P_RdRp", 37, "KmB"), ("P_HA", 500, "KmC"), ("P_NP", 433, "KmD"), ("P_NA", 100, "KmE"), ("P_M1", 2932, "KmF"),
           ("P_M2", 40, "KmG"), ("P_NEP", 157, "KmH"))
HALF_SATURATION = {"KmB": "N_P_RdRp", "KmC": "N_P_HA", "KmD": "N_P_NP", "KmE": "N_P_NA", "KmF": "N_P_M1", "KmG": "N_P_M2", "KmH": "N_P_NEP"}
# PEtab's noise formulas of the nuclear fractions: a constant times scale_sigma_FracNucInt (one per observable)
FRAC_NUC_SD = {"IntNucOffset": 13.0334748500416, "FracNucInt_1": 3.10956052629092, "FracNucInt_2": 3.44650910342625, "FracNucInt_3": 1.96540708251497,
               "FracNucInt_4": 3.03676774438437, "FracNucInt_5": 4.00311961683219, "FracNucInt_6": 4.8783911282307, "FracNucInt_7": 3.96353798182046,
               "FracNucInt_8": 4.8820897165046}
# the log-scale observables and what they are the log of; the sigma each estimates
LOG_OBSERVABLES = {"RM5": ("R_M5_Cell", "sigma_RM5"), "RVSegTot": ("(vRNA_offset + R_V_seg_tot)", "sigma_RV"), "RCSegTot": ("R_C_seg_tot", "sigma_RC"),
                   "Vrel": ("V_rel_Cell", "sigma_Vrel")}


def sp(name):
    return f"{name}_{COMP}"


def stoich(species, n=1):
    """One side's term: the species, or ``n species`` (no brackets: a bracket in Antimony is a concentration)."""
    return f"{n} {sp(species)}" if n != 1 else sp(species)


class InfluenzaReplication_Laske_PLOSComputBiol2019(PyAntiGenModule):
    """The 58 reactions and the rules of the derived constants."""

    def build(self):
        def rxn(name, reactants, products, rate):
            """reactants / products: (species, stoichiometry) pairs or species names."""
            def side(items):
                return [stoich(*i) if isinstance(i, tuple) else stoich(i) for i in items]
            self.add_reaction(name, side(reactants), side(products), "custom", rate)

        # --- entry: attachment to a high- or low-affinity site, uptake into the endosome
        for a in AFFINITY:
            rxn(f"V_ex_attachment_{a}", ["V_ex", f"B_att_{a}"], [f"V_att_{a}"], f"k_att_{a} * {sp('V_ex')} * {sp('B_att_' + a)}")
            rxn(f"V_att_{a}_dissociation", [f"V_att_{a}"], ["V_ex", f"B_att_{a}"], f"k_dis_{a} * {sp('V_att_' + a)}")
            rxn(f"V_att_{a}_endocytosis", [f"V_att_{a}"], ["V_end", f"B_att_{a}"], f"k_end * {sp('V_att_' + a)}")
        rxn("V_end_degradation", ["V_end"], [], f"k_deg_end * {sp('V_end')}")
        rxn("V_end_fusion", ["V_end"], [("Vp_cyt", 8)], f"k_fus * {sp('V_end')}")
        rxn("Vp_cyt_import", ["Vp_cyt"], ["Vp_nuc"], f"k_imp * {sp('Vp_cyt')}")
        # --- the template RNAs: cRNA made by the vRNPs, vRNA made by the cRNPs; each binds the polymerase and, with 71 NP, becomes the next template
        for rna, producer, synthesis, made in (("R_C", "Vp_nuc", "k_syn_R_C", "Cp"), ("R_V", "Cp", "k_syn_R_V", "Vp_nuc")):
            rxn(f"{rna}_synthesis", [producer], [producer, rna], f"{synthesis} * {sp(producer)}")
            rxn(f"{rna}_degradation", [rna], [], f"k_deg_R * {sp(rna)}")
            rxn(f"{rna}_binding_of_RdRp", [rna, "P_RdRp"], [f"{rna}_RdRp"], f"k_bind_RdRp * {sp(rna)} * {sp('P_RdRp')}")
            rxn(f"{rna}_RdRp_degradation", [f"{rna}_RdRp"], [], f"k_deg_R_RdRp * {sp(rna + '_RdRp')}")
            rxn(f"{made}_synthesis_from_{rna}", [f"{rna}_RdRp", ("P_NP", 71)], [made], f"k_bind_NP * {sp(rna + '_RdRp')} * {sp('P_NP')}")
            rxn(f"{made}_degradation_after_{rna}", [made], [], f"k_deg_Rnp * {sp(made)}")
        # --- mRNAs and proteins
        for i in SEGMENT_LENGTHS:
            rxn(f"R_M{i}_synthesis", ["Vp_nuc"], ["Vp_nuc", f"R_M{i}"], f"k_syn_R_M{i}_rel * {sp('Vp_nuc')}")
            rxn(f"R_M{i}_degradation", [f"R_M{i}"], [], f"k_deg_R_M * {sp('R_M' + str(i))}")
        for mrna, protein, share in PROTEINS:
            rxn(f"{protein}_synthesis", [mrna], [mrna, protein], f"k_syn_P_rel{share} * {sp(mrna)}")
        rxn("P_RdRp_complex_formation", ["P_B1", "P_B2", "P_PA"], ["P_RdRp"], f"k_RdRp * {sp('P_B1')} * {sp('P_B2')} * {sp('P_PA')}")
        # --- the vRNP leaves the nucleus bound to M1 and is packaged into a virion
        rxn("Vp_nuc_binding_of_P_M1", ["Vp_nuc", ("P_M1", 8.5)], ["Vp_nuc_M1"], f"k_bind_M1 * {sp('Vp_nuc')} * {sp('P_M1')}")
        rxn("Vp_nuc_M1_export", ["Vp_nuc_M1", "P_NEP"], ["Vp_cyt_M1"], f"k_exp_Vp_nuc_M1 * {sp('Vp_nuc_M1')} * {sp('P_NEP')}")
        for species in ("Vp_nuc_M1", "Vp_cyt_M1"):
            rxn(f"{species}_degradation", [species], [], f"k_deg_Rnp * {sp(species)}")
        numerator = " * ".join(sp(s) for s, _n, _k in RELEASE)
        saturation = " * ".join(f"({sp(s)} + {k})" for s, _n, k in RELEASE if k)
        rxn("Vp_cyt_M1_virion_release", [(s, n) for s, n, _k in RELEASE], ["V_rel"], f"k_rel * {numerator} / ({saturation})")

        # --- the constants the SBML derives from others (through ModelValue_N aliases there)
        for a in AFFINITY:
            self.add_rule(f"k_dis_{a} := k_att_{a} / K_eq_{a}")
        self.add_rule("k_deg_end := ((1 - F_fus) / F_fus) * k_fus")
        self.add_rule("k_syn_P_rel := k_syn_P / D_rib")
        for i in SEGMENT_LENGTHS:
            self.add_rule(f"k_syn_R_M{i}_rel := k_syn_R_M / L{i} / 8")
        for km, n in HALF_SATURATION.items():
            self.add_rule(f"{km} := K_V_rel * {n}")
        # --- sums of species that PEtab observes
        self.add_rule(f"R_C_total_0 := {sp('Cp')} + {sp('R_C_RdRp')} + {sp('R_C')}")
        self.add_rule("R_C_seg_tot := R_C_total_0 / 8")
        self.add_rule("R_V_total_0 := 8 * (" + " + ".join(sp(s) for s in ("V_att_Hi", "V_att_Lo", "V_end")) + ") + " + " + ".join(
            sp(s) for s in ("Vp_cyt_M1", "Vp_nuc_M1", "Vp_cyt", "Vp_nuc", "R_V")))
        self.add_rule("R_V_seg_tot := R_V_total_0 / 8")
        self.add_rule(f"RNP_nuc := {sp('Vp_nuc_M1')} + {sp('Vp_nuc')}")
        self.add_rule(f"RNP_cyt := 8 * {sp('V_end')} + {sp('Vp_cyt')} + {sp('Vp_cyt_M1')}")
        self.add_rule("F_rnp_nuc := (RNP_nuc / (RNP_nuc + RNP_cyt)) * 100")


class Observables_Laske_PLOSComputBiol2019(PyAntiGenModule):
    """PEtab's 13 observables and the sigma of each (see the module's description)."""

    def build(self):
        for obs, (quantity, sigma) in LOG_OBSERVABLES.items():
            self.add_rule(f"{obs} := log({quantity})")
            self.add_rule(f"noise_{obs} := {sigma}")
        for obs, factor in FRAC_NUC_SD.items():
            self.add_rule(f"{obs} := Int_nuc_off" if obs == "IntNucOffset" else f"{obs} := F_rnp_nuc + Int_nuc_off")
            self.add_rule(f"noise_{obs} := {factor!r} * scale_sigma_FracNucInt")
