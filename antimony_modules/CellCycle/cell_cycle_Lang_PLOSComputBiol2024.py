"""The G1/S and G2/M cell-cycle network of Lang et al. (PLoS Comput Biol 2024): CDK-cyclin complexes with their inhibitors, the E2F and FOXM1 transcription factors and
their promoters, the APC/C with its activators and the PP2A-B55 / ENSA / Greatwall switch, in a cytoplasm and a nucleus joined by the nuclear pore.

The SBML is a rule-based model written out: 124 species (a protein in each of its phosphorylation and binding states, in the cytoplasm ``Cyt`` and in the nucleus ``Nuc``,
plus the pore protein ``NUP`` in the pore ``Num``) and 669 mass-action reactions. Its structure is regular, and the module states it once:

    SPECIES        74 species, named here by what they are (the SBML's own name is kept next to it). 50 are in both compartments, 23 (promoters and their complexes) in the
                   nucleus only, and NUP in the pore
    RULES          the reactions of one compartment, each under its rate constant: all 234 repeat, with the same constant, in the cytoplasm and in the nucleus (a loop over
                   the two compartments)
    NUCLEAR_RULES  the promoter chemistry (71 reactions), nucleus only; TRANSLATION: a promoter complex makes its protein, in the cytoplasm (14)
    CYTOPLASMIC_RULES  the ten synthesis reactions of the cytoplasm
    transport      the 50 shuttling species cross the pore both ways, 100 reactions with a rate constant each; the constants' names follow the species' (``kImIm<species>_1``)

A rate is the SBML's, ``k * (reactants) * volume``: the engine writes a species in a rate as its concentration, so the volumes the SBML does not divide by are put back
(``V_Cyt``, ``V_Nuc`` are 1, ``V_Num`` is 0.009). Six reactions of the SBML carry a rate constant ``_rateLaw1`` that is 0 and that PEtab does not mention (Skp2 degrading
p27): they are not in the model. The SBML's eight rules (the totals ``tCCNE`` ... and the activities ``ApcCdh`` and ``aCCNB``) are not used by any reaction or observable.

PEtab's observables are one of eight proteins in each compartment: ``obs_<protein>__<nuc|cyt>_median = o<X> + s<X> * (sum of the species that carry it)``, and the noise of
each is ``noiseParameter1 + noiseParameter2_<protein>_<nuc|cyt> * observable``. Both are rules of the model; the loss reads the noise rule ``noise_<observable>`` as the
sigma of each point (``noise_variable``), and the 17 noise parameters are fitted like the others.
"""
import re

from pyantigen.generate.module_base import PyAntiGenModule

CELL_COMPARTMENTS = ("Cyt", "Nuc")

# alias: (the SBML's name of the species, where it is: "CN" cytoplasm and nucleus, "N" nucleus only, "M" the nuclear pore)
SPECIES = {
    "APCp_Emi1_Cdh1": ("APC_FBXO5_1_FZR1_CDC20_2_Ser355p__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_", "CN"),
    "APCu_Emi1_Cdh1": ("APC_FBXO5_1_FZR1_CDC20_2_Ser355u__FBXO5_APC_1_FZR1_3_Ser182u__FZR1_APC_2_FBXO5_3_nTermu_", "CN"),
    "APCp_Cdc20": ("APC_FBXO5_FZR1_CDC20_1_Ser355p__CDC20_APC_1_", "CN"),
    "APCp_Cdh1": ("APC_FBXO5_FZR1_CDC20_1_Ser355p__FZR1_APC_1_FBXO5_nTermu_", "CN"),
    "APCu_Cdh1": ("APC_FBXO5_FZR1_CDC20_1_Ser355u__FZR1_APC_1_FBXO5_nTermu_", "CN"),
    "APCp": ("APC_FBXO5_FZR1_CDC20_Ser355p_", "CN"),
    "APCu": ("APC_FBXO5_FZR1_CDC20_Ser355u_", "CN"),
    "CycA": ("CCNA_CDKN1A_B_", "CN"),
    "CycA_p21u": ("CCNA_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_", "CN"),
    "CycA_p27p": ("CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_", "CN"),
    "CycA_p27u": ("CCNA_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_", "CN"),
    "CycBp": ("CCNB_CDK1_Thr14_Tyr15p_CDKN1A_", "CN"),
    "CycBp_p21u": ("CCNB_CDK1_Thr14_Tyr15p_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_", "CN"),
    "CycBu": ("CCNB_CDK1_Thr14_Tyr15u_CDKN1A_", "CN"),
    "CycBu_p21u": ("CCNB_CDK1_Thr14_Tyr15u_CDKN1A_1__CDKN1A_CCNE_A_B_1_Ser130u_", "CN"),
    "CycD": ("CCND", "CN"),
    "CycE": ("CCNE_CDKN1A_B_", "CN"),
    "CycE_p21u": ("CCNE_CDKN1A_B_1__CDKN1A_CCNE_A_B_1_Ser130u_", "CN"),
    "CycE_p27p": ("CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187p_", "CN"),
    "CycE_p27u": ("CCNE_CDKN1A_B_1__CDKN1B_CCNE_A_1_Thr187u_", "CN"),
    "Cdc20": ("CDC20_APC_", "CN"),
    "Cdc25p": ("CDC25_pSitesp_", "CN"),
    "Cdc25u": ("CDC25_pSitesu_", "CN"),
    "p21p": ("CDKN1A_CCNE_A_B_Ser130p_", "CN"),
    "p21u": ("CDKN1A_CCNE_A_B_Ser130u_", "CN"),
    "p27p": ("CDKN1B_CCNE_A_Thr187p_", "CN"),
    "p27u": ("CDKN1B_CCNE_A_Thr187u_", "CN"),
    "E2Fp_Rbu": ("E2F_DBD_RB1_1_Ser332p__RB1_E2F_1_Ser807_Ser811u_", "CN"),
    "E2Fu_Rbu": ("E2F_DBD_RB1_1_Ser332u__RB1_E2F_1_Ser807_Ser811u_", "CN"),
    "E2Fp": ("E2F_DBD_RB1_Ser332p_", "CN"),
    "E2Fu": ("E2F_DBD_RB1_Ser332u_", "CN"),
    "Ensap_B55": ("ENSA_ARPP19_PPP2R2B_1_Ser62_Ser67p__PPP2R2B_ENSA_ARPP19_1_", "CN"),
    "Ensap": ("ENSA_ARPP19_PPP2R2B_Ser62_Ser67p_", "CN"),
    "Ensau": ("ENSA_ARPP19_PPP2R2B_Ser62_Ser67u_", "CN"),
    "Emi1p": ("FBXO5_APC_FZR1_Ser182p_", "CN"),
    "Emi1u": ("FBXO5_APC_FZR1_Ser182u_", "CN"),
    "FoxM1p": ("FOXM1_DBD_Thr600p_", "CN"),
    "FoxM1u": ("FOXM1_DBD_Thr600u_", "CN"),
    "FoxO": ("FOXO_DBD_", "CN"),
    "Cdh1p": ("FZR1_APC_FBXO5_nTermp_", "CN"),
    "Cdh1u": ("FZR1_APC_FBXO5_nTermu_", "CN"),
    "Gwlp": ("MASTL_Thr198p_", "CN"),
    "Gwlu": ("MASTL_Thr198u_", "CN"),
    "B55": ("PPP2R2B_ENSA_ARPP19_", "CN"),
    "Rbp": ("RB1_E2F_Ser807_Ser811p_", "CN"),
    "Rbu": ("RB1_E2F_Ser807_Ser811u_", "CN"),
    "Skp2": ("SKP2", "CN"),
    "p53": ("TP53_DBD_Ser15p_", "CN"),
    "Wee1p": ("WEE1_Ser123p_", "CN"),
    "Wee1u": ("WEE1_Ser123u_", "CN"),
    "PromA": ("CCNA_promoter_E2F_", "N"),
    "PromA_E2Fp": ("CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_", "N"),
    "PromA_E2Fu": ("CCNA_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_", "N"),
    "PromB": ("CCNB_promoter_FOXM1_", "N"),
    "PromB_FoxM1p": ("CCNB_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_", "N"),
    "PromE": ("CCNE_promoter_E2F_", "N"),
    "PromE_E2Fp": ("CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332p_", "N"),
    "PromE_E2Fu": ("CCNE_promoter_E2F_1__E2F_DBD_1_RB1_Ser332u_", "N"),
    "PromC20": ("CDC20_promoter_FOXM1_", "N"),
    "PromC20_FoxM1p": ("CDC20_promoter_FOXM1_1__FOXM1_DBD_1_Thr600p_", "N"),
    "Promp21": ("CDKN1A_promoter_TP53_", "N"),
    "Promp21_p53": ("CDKN1A_promoter_TP53_1__TP53_DBD_1_Ser15p_", "N"),
    "Promp27": ("CDKN1B_promoter_FOXO_", "N"),
    "Promp27_FoxO": ("CDKN1B_promoter_FOXO_1__FOXO_DBD_1_", "N"),
    "PromE2F_E2Fp": ("E2F_DBD_1_RB1_Ser332p__E2F_promoter_E2F_1_", "N"),
    "PromEmi1_E2Fp": ("E2F_DBD_1_RB1_Ser332p__FBXO5_promoter_E2F_1_", "N"),
    "PromFoxM1_E2Fp": ("E2F_DBD_1_RB1_Ser332p__FOXM1_promoter_E2F_1_", "N"),
    "PromE2F_E2Fu": ("E2F_DBD_1_RB1_Ser332u__E2F_promoter_E2F_1_", "N"),
    "PromEmi1_E2Fu": ("E2F_DBD_1_RB1_Ser332u__FBXO5_promoter_E2F_1_", "N"),
    "PromFoxM1_E2Fu": ("E2F_DBD_1_RB1_Ser332u__FOXM1_promoter_E2F_1_", "N"),
    "PromE2F": ("E2F_promoter_E2F_", "N"),
    "PromEmi1": ("FBXO5_promoter_E2F_", "N"),
    "PromFoxM1": ("FOXM1_promoter_E2F_", "N"),
    "NUP": ("NUP_pSitesu_", "M"),
}

# the reactions of one compartment, under their rate constants; "A + B -> C" with an empty side for a source or a sink
RULES = {
    "kDeE2f1": ("E2Fu -> ", "E2Fp -> ", "E2Fu_Rbu -> Rbu", "E2Fp_Rbu -> Rbu",),
    "kPhRbD": ("CycD + E2Fu_Rbu -> CycD + E2Fu + Rbp", "CycD + E2Fp_Rbu -> CycD + E2Fp + Rbp", "CycD + Rbu -> CycD + Rbp",),
    "kPhRbE": ("CycE + E2Fu_Rbu -> CycE + E2Fu + Rbp", "CycE + E2Fp_Rbu -> CycE + E2Fp + Rbp", "CycE + Rbu -> CycE + Rbp",),
    "kPhRb": (
        "CycA + E2Fu_Rbu -> E2Fu + CycA + Rbp",
        "CycA + E2Fp_Rbu -> E2Fp + CycA + Rbp",
        "CycBu + E2Fu_Rbu -> E2Fu + CycBu + Rbp",
        "CycBu + E2Fp_Rbu -> E2Fp + CycBu + Rbp",
        "CycA + Rbu -> CycA + Rbp",
        "CycBu + Rbu -> CycBu + Rbp",
    ),
    "kPhE2f": ("E2Fu + CycA -> E2Fp + CycA", "CycA + E2Fu_Rbu -> CycA + E2Fp_Rbu", "E2Fu + CycBu -> E2Fp + CycBu", "CycBu + E2Fu_Rbu -> CycBu + E2Fp_Rbu",),
    "kDpE2f1": ("E2Fp -> E2Fu", "E2Fp_Rbu -> E2Fu_Rbu",),
    "kDpE2f2": ("E2Fp + B55 -> E2Fu + B55", "E2Fp_Rbu + B55 -> E2Fu_Rbu + B55",),
    "kDeE2f2": ("E2Fp + Skp2 -> Skp2", "E2Fp_Rbu + Skp2 -> Rbu + Skp2",),
    "kDeCe": ("CycE -> ", "CycE_p21u -> p21u", "CycE_p27u -> p27u", "CycE_p27p -> p27p",),
    "kPhCeE": ("CycE + CycE -> CycE", "CycE + CycE_p21u -> CycE + p21u", "CycE + CycE_p27u -> CycE + p27u", "CycE + CycE_p27p -> CycE + p27p",),
    "kDpRb": ("Rbp -> Rbu",),
    "kDpApc_1": ("APCp_Cdc20 -> APCu + Cdc20", "APCp -> APCu", "APCp_Emi1_Cdh1 -> APCu_Emi1_Cdh1", "APCp_Cdh1 -> APCu_Cdh1",),
    "kDpApc_2": (
        "B55 + APCp_Cdc20 -> B55 + APCu + Cdc20",
        "B55 + APCp -> B55 + APCu",
        "B55 + APCp_Emi1_Cdh1 -> B55 + APCu_Emi1_Cdh1",
        "B55 + APCp_Cdh1 -> B55 + APCu_Cdh1",
    ),
    "kPhApcA": (
        "CycA + APCu -> CycA + APCp",
        "CycA + APCu_Cdh1 -> CycA + APCp_Cdh1",
        "CycA + APCu_Emi1_Cdh1 -> CycA + APCp_Emi1_Cdh1",
        "CycBu + APCu -> CycBu + APCp",
        "CycBu + APCu_Cdh1 -> CycBu + APCp_Cdh1",
        "CycBu + APCu_Emi1_Cdh1 -> CycBu + APCp_Emi1_Cdh1",
    ),
    "kPhCdhA": ("CycA + APCu_Cdh1 -> CycA + APCu + Cdh1p", "CycA + APCp_Cdh1 -> CycA + APCp + Cdh1p", "CycA + Cdh1u -> CycA + Cdh1p",),
    "kPhCAEE": ("CycE + APCu_Emi1_Cdh1 -> CycE + APCu + Cdh1p + Emi1u", "CycE + APCp_Emi1_Cdh1 -> CycE + APCp + Cdh1p + Emi1u",),
    "kPhCAEA": ("CycA + APCu_Emi1_Cdh1 -> CycA + APCu + Cdh1p + Emi1u", "CycA + APCp_Emi1_Cdh1 -> CycA + APCp + Cdh1p + Emi1u",),
    "kPhCAEB": ("CycBu + APCu_Emi1_Cdh1 -> CycBu + APCu + Cdh1p + Emi1u", "CycBu + APCp_Emi1_Cdh1 -> CycBu + APCp + Cdh1p + Emi1u",),
    "kPhCdhE": ("CycE + APCu_Cdh1 -> CycE + APCu + Cdh1p", "CycE + APCp_Cdh1 -> CycE + APCp + Cdh1p", "CycE + Cdh1u -> CycE + Cdh1p",),
    "kDeEmi1": ("APCu_Emi1_Cdh1 -> APCu_Cdh1", "Emi1u -> ", "APCp_Emi1_Cdh1 -> APCp_Cdh1", "Emi1p -> ",),
    "kDeEmi2": ("APCu_Emi1_Cdh1 -> APCu_Cdh1", "APCp_Emi1_Cdh1 -> APCp_Cdh1",),
    "kPhEmiA": ("CycA + APCu_Emi1_Cdh1 -> CycA + APCu_Cdh1 + Emi1p", "CycA + APCp_Emi1_Cdh1 -> CycA + APCp_Cdh1 + Emi1p", "CycA + Emi1u -> CycA + Emi1p",),
    "kPhEmiB": (
        "CycBu + APCu_Emi1_Cdh1 -> CycBu + APCu_Cdh1 + Emi1p",
        "CycBu + APCp_Emi1_Cdh1 -> CycBu + APCp_Cdh1 + Emi1p",
        "CycBu + Emi1u -> CycBu + Emi1p",
    ),
    "kDpEmi": ("Emi1p -> Emi1u",),
    "kDeEmi3": ("Emi1p -> ",),
    "kPhCdhB": ("CycBu + Cdh1u -> CycBu + Cdh1p", "CycBu + APCu_Cdh1 -> CycBu + APCu + Cdh1p", "CycBu + APCp_Cdh1 -> CycBu + APCp + Cdh1p",),
    "kDpCdh": ("Cdh1p -> Cdh1u",),
    "kDeCa1": ("CycA -> ", "CycA_p21u -> p21u", "CycA_p27u -> p27u", "CycA_p27p -> p27p",),
    "kPhCeA": ("CycE + CycA -> CycA", "CycA + CycE_p21u -> CycA + p21u", "CycA + CycE_p27u -> CycA + p27u", "CycA + CycE_p27p -> CycA + p27p",),
    "kDeCa2": (
        "CycA + APCu_Cdh1 -> APCu_Cdh1",
        "CycA + APCp_Cdh1 -> APCp_Cdh1",
        "APCu_Cdh1 + CycA_p21u -> APCu_Cdh1 + p21u",
        "APCp_Cdh1 + CycA_p21u -> APCp_Cdh1 + p21u",
        "APCu_Cdh1 + CycA_p27u -> APCu_Cdh1 + p27u",
        "APCp_Cdh1 + CycA_p27u -> APCp_Cdh1 + p27u",
        "APCu_Cdh1 + CycA_p27p -> APCu_Cdh1 + p27p",
        "APCp_Cdh1 + CycA_p27p -> APCp_Cdh1 + p27p",
    ),
    "kDeCa3": (
        "CycA + APCp_Cdc20 -> APCp_Cdc20",
        "APCp_Cdc20 + CycA_p21u -> APCp_Cdc20 + p21u",
        "APCp_Cdc20 + CycA_p27u -> APCp_Cdc20 + p27u",
        "APCp_Cdc20 + CycA_p27p -> APCp_Cdc20 + p27p",
    ),
    "kDeFox1": ("FoxM1u -> ", "FoxM1p -> ",),
    "kDeFox2": ("APCu_Cdh1 + FoxM1u -> APCu_Cdh1", "APCp_Cdh1 + FoxM1u -> APCp_Cdh1", "APCu_Cdh1 + FoxM1p -> APCu_Cdh1", "APCp_Cdh1 + FoxM1p -> APCp_Cdh1",),
    "kPhFoxE": ("CycE + FoxM1u -> CycE + FoxM1p",),
    "kPhFoxA": ("CycA + FoxM1u -> CycA + FoxM1p",),
    "kPhFoxB": ("CycBu + FoxM1u -> CycBu + FoxM1p",),
    "kDpFox": ("FoxM1p -> FoxM1u",),
    "kDeCb1": ("CycBu -> ", "CycBp -> ", "CycBu_p21u -> p21u", "CycBp_p21u -> p21u",),
    "kDeCb2": (
        "CycBu + APCu_Cdh1 -> APCu_Cdh1",
        "CycBu + APCp_Cdh1 -> APCp_Cdh1",
        "APCu_Cdh1 + CycBp -> APCu_Cdh1",
        "APCp_Cdh1 + CycBp -> APCp_Cdh1",
        "APCu_Cdh1 + CycBu_p21u -> APCu_Cdh1 + p21u",
        "APCp_Cdh1 + CycBu_p21u -> APCp_Cdh1 + p21u",
        "APCu_Cdh1 + CycBp_p21u -> APCu_Cdh1 + p21u",
        "APCp_Cdh1 + CycBp_p21u -> APCp_Cdh1 + p21u",
    ),
    "kDeCb3": (
        "CycBu + APCp_Cdc20 -> APCp_Cdc20",
        "APCp_Cdc20 + CycBp -> APCp_Cdc20",
        "APCp_Cdc20 + CycBu_p21u -> APCp_Cdc20 + p21u",
        "APCp_Cdc20 + CycBp_p21u -> APCp_Cdc20 + p21u",
    ),
    "kDeCdc_1": ("Cdc20 -> ", "APCp_Cdc20 -> APCp",),
    "kDeCdc_2": (
        "Cdc20 + APCu_Cdh1 -> APCu_Cdh1",
        "Cdc20 + APCp_Cdh1 -> APCp_Cdh1",
        "APCp_Cdc20 + APCu_Cdh1 -> APCp + APCu_Cdh1",
        "APCp_Cdc20 + APCp_Cdh1 -> APCp + APCp_Cdh1",
    ),
    "kWee2": ("CycBu + Wee1u -> Wee1u + CycBp", "Wee1u + CycBu_p21u -> Wee1u + CycBp_p21u",),
    "kWee1": ("CycBu + Wee1p -> CycBp + Wee1p", "Wee1p + CycBu_p21u -> Wee1p + CycBp_p21u",),
    "kCdc25_2": ("CycBp + Cdc25p -> CycBu + Cdc25p", "Cdc25p + CycBp_p21u -> Cdc25p + CycBu_p21u",),
    "kCdc25_1": ("CycBp + Cdc25u -> CycBu + Cdc25u", "Cdc25u + CycBp_p21u -> Cdc25u + CycBu_p21u",),
    "kPhC25B": ("CycBu + Cdc25u -> CycBu + Cdc25p",),
    "kPhC25A": ("CycA + Cdc25u -> CycA + Cdc25p",),
    "kDpCdc25": ("B55 + Cdc25p -> B55 + Cdc25u",),
    "kDpWee": ("B55 + Wee1p -> B55 + Wee1u",),
    "kPhWeeA": ("CycA + Wee1u -> CycA + Wee1p",),
    "kPhWeeB": ("CycBu + Wee1u -> CycBu + Wee1p",),
    "kPhGw": ("CycBu + Gwlu -> CycBu + Gwlp",),
    "kDpGw1": ("Gwlp -> Gwlu",),
    "kDpGw2": ("B55 + Gwlp -> B55 + Gwlu",),
    "kPhEnsa": ("Gwlp + Ensau -> Gwlp + Ensap",),
    "kDpEnsa": ("Ensap_B55 -> B55 + Ensau",),
    "kAsE2fRb": ("E2Fu + Rbu -> E2Fu_Rbu", "E2Fp + Rbu -> E2Fp_Rbu",),
    "kDiE2fRb": ("E2Fu_Rbu -> E2Fu + Rbu", "E2Fp_Rbu -> E2Fp + Rbu",),
    "kAsACdh": ("APCu + Cdh1u -> APCu_Cdh1", "APCp + Cdh1u -> APCp_Cdh1",),
    "kDiACdh": ("APCu_Cdh1 -> APCu + Cdh1u", "APCp_Cdh1 -> APCp + Cdh1u",),
    "kAsACE": ("APCu_Cdh1 + Emi1u -> APCu_Emi1_Cdh1", "Emi1u + APCp_Cdh1 -> APCp_Emi1_Cdh1",),
    "kDiACE": ("APCu_Emi1_Cdh1 -> APCu_Cdh1 + Emi1u", "APCp_Emi1_Cdh1 -> Emi1u + APCp_Cdh1",),
    "kAspACdc": ("Cdc20 + APCp -> APCp_Cdc20",),
    "kDipACdc": ("APCp_Cdc20 -> Cdc20 + APCp",),
    "kAspEB55": ("B55 + Ensap -> Ensap_B55",),
    "kDipEB55": ("Ensap_B55 -> B55 + Ensap",),
    "kDeSkp2_1": ("Skp2 -> ",),
    "kDeSkp2_2": ("APCu_Cdh1 + Skp2 -> APCu_Cdh1", "APCp_Cdh1 + Skp2 -> APCp_Cdh1",),
    "kDeCDKN1A_1": ("p21u -> ", "CycA_p21u -> CycA", "CycE_p21u -> CycE", "CycBu_p21u -> CycBu", "CycBp_p21u -> CycBp", "p21p -> ",),
    "kDeCDKN1A_2": (
        "Skp2 + p21u -> Skp2",
        "Skp2 + p21p -> Skp2",
        "Skp2 + CycA_p21u -> CycA + Skp2",
        "Skp2 + CycE_p21u -> CycE + Skp2",
        "Skp2 + CycBu_p21u -> CycBu + Skp2",
        "Skp2 + CycBp_p21u -> CycBp + Skp2",
    ),
    "kAsCdkn1aC": ("CycA + p21u -> CycA_p21u", "CycE + p21u -> CycE_p21u", "CycBu + p21u -> CycBu_p21u", "CycBp + p21u -> CycBp_p21u",),
    "kPhCDKN1AByCe": (
        "CycE + p21u -> CycE + p21p",
        "CycE + CycA_p21u -> CycE + CycA + p21p",
        "CycE + CycE_p21u -> CycE + CycE + p21p",
        "CycE + CycBu_p21u -> CycE + CycBu + p21p",
        "CycE + CycBp_p21u -> CycE + CycBp + p21p",
    ),
    "kPhCDKN1AByCa": (
        "CycA + p21u -> CycA + p21p",
        "CycA + CycA_p21u -> CycA + CycA + p21p",
        "CycA + CycE_p21u -> CycE + CycA + p21p",
        "CycA + CycBu_p21u -> CycA + CycBu + p21p",
        "CycA + CycBp_p21u -> CycA + CycBp + p21p",
    ),
    "kPhCDKN1AByCb": (
        "CycBu + p21u -> CycBu + p21p",
        "CycBu + CycA_p21u -> CycA + CycBu + p21p",
        "CycBu + CycE_p21u -> CycE + CycBu + p21p",
        "CycBu + CycBu_p21u -> CycBu + CycBu + p21p",
        "CycBu + CycBp_p21u -> CycBu + CycBp + p21p",
    ),
    "kDeCDKN1B_1": ("p27u -> ", "CycA_p27u -> CycA", "CycE_p27u -> CycE", "p27p -> ", "CycA_p27p -> CycA", "CycE_p27p -> CycE",),
    "kAsCdkn1bC": ("CycA + p27u -> CycA_p27u", "CycE + p27u -> CycE_p27u", "CycA + p27p -> CycA_p27p", "CycE + p27p -> CycE_p27p",),
    "kPhCDKN1BByCe": ("CycE + p27u -> CycE + p27p", "CycE + CycA_p27u -> CycE + CycA_p27p", "CycE + CycE_p27u -> CycE + CycE_p27p",),
    "kPhCDKN1BByCa": ("CycA + p27u -> CycA + p27p", "CycA + CycA_p27u -> CycA + CycA_p27p", "CycA + CycE_p27u -> CycA + CycE_p27p",),
    "kPhCDKN1BByCb": ("CycBu + p27u -> CycBu + p27p", "CycBu + CycA_p27u -> CycBu + CycA_p27p", "CycBu + CycE_p27u -> CycBu + CycE_p27p",),
    "kDiCdkn1aC": ("CycA_p21u -> CycA + p21u", "CycE_p21u -> CycE + p21u", "CycBu_p21u -> CycBu + p21u", "CycBp_p21u -> CycBp + p21u",),
    "kDpCDKN1A": ("p21p -> p21u",),
    "kDeCDKN1B_2": ("Skp2 + p27p -> Skp2", "Skp2 + CycA_p27p -> CycA + Skp2", "Skp2 + CycE_p27p -> CycE + Skp2",),
    "kDiCdkn1bC": ("CycA_p27u -> CycA + p27u", "CycE_p27u -> CycE + p27u", "CycA_p27p -> CycA + p27p", "CycE_p27p -> CycE + p27p",),
    "kDpCDKN1B": ("p27p -> p27u", "CycA_p27p -> CycA_p27u", "CycE_p27p -> CycE_p27u",),
}
NUCLEAR_RULES = {
    "kAsFPcb": ("FoxM1p + PromB -> PromB_FoxM1p",),
    "kDiFPcb": ("PromB_FoxM1p -> FoxM1p + PromB",),
    "kDeE2f1": (
        "PromE_E2Fu -> PromE",
        "PromA_E2Fu -> PromA",
        "PromE2F_E2Fu -> PromE2F",
        "PromEmi1_E2Fu -> PromEmi1",
        "PromFoxM1_E2Fu -> PromFoxM1",
        "PromE_E2Fp -> PromE",
        "PromA_E2Fp -> PromA",
        "PromE2F_E2Fp -> PromE2F",
        "PromEmi1_E2Fp -> PromEmi1",
        "PromFoxM1_E2Fp -> PromFoxM1",
    ),
    "kPhE2f": (
        "CycA + PromE_E2Fu -> CycA + PromE_E2Fp",
        "CycA + PromA_E2Fu -> CycA + PromA_E2Fp",
        "CycA + PromE2F_E2Fu -> CycA + PromE2F_E2Fp",
        "CycA + PromEmi1_E2Fu -> CycA + PromEmi1_E2Fp",
        "CycA + PromFoxM1_E2Fu -> CycA + PromFoxM1_E2Fp",
        "CycBu + PromE_E2Fu -> CycBu + PromE_E2Fp",
        "CycBu + PromA_E2Fu -> CycBu + PromA_E2Fp",
        "CycBu + PromE2F_E2Fu -> CycBu + PromE2F_E2Fp",
        "CycBu + PromEmi1_E2Fu -> CycBu + PromEmi1_E2Fp",
        "CycBu + PromFoxM1_E2Fu -> CycBu + PromFoxM1_E2Fp",
    ),
    "kDpE2f1": (
        "PromE_E2Fp -> PromE_E2Fu",
        "PromA_E2Fp -> PromA_E2Fu",
        "PromE2F_E2Fp -> PromE2F_E2Fu",
        "PromEmi1_E2Fp -> PromEmi1_E2Fu",
        "PromFoxM1_E2Fp -> PromFoxM1_E2Fu",
    ),
    "kDpE2f2": (
        "B55 + PromE_E2Fp -> B55 + PromE_E2Fu",
        "B55 + PromA_E2Fp -> B55 + PromA_E2Fu",
        "B55 + PromE2F_E2Fp -> B55 + PromE2F_E2Fu",
        "B55 + PromEmi1_E2Fp -> B55 + PromEmi1_E2Fu",
        "B55 + PromFoxM1_E2Fp -> B55 + PromFoxM1_E2Fu",
    ),
    "kDeE2f2": (
        "PromE_E2Fp + Skp2 -> PromE + Skp2",
        "PromA_E2Fp + Skp2 -> PromA + Skp2",
        "PromE2F_E2Fp + Skp2 -> PromE2F + Skp2",
        "PromEmi1_E2Fp + Skp2 -> PromEmi1 + Skp2",
        "PromFoxM1_E2Fp + Skp2 -> PromFoxM1 + Skp2",
    ),
    "kDeFox1": ("PromB_FoxM1p -> PromB", "PromC20_FoxM1p -> PromC20",),
    "kDeFox2": (
        "APCu_Cdh1 + PromB_FoxM1p -> APCu_Cdh1 + PromB",
        "APCp_Cdh1 + PromB_FoxM1p -> APCp_Cdh1 + PromB",
        "APCu_Cdh1 + PromC20_FoxM1p -> APCu_Cdh1 + PromC20",
        "APCp_Cdh1 + PromC20_FoxM1p -> APCp_Cdh1 + PromC20",
    ),
    "kDpFox": ("PromC20_FoxM1p -> FoxM1u + PromC20", "PromB_FoxM1p -> FoxM1u + PromB",),
    "kAsFPcdc": ("FoxM1p + PromC20 -> PromC20_FoxM1p",),
    "kDiFPcdc": ("PromC20_FoxM1p -> FoxM1p + PromC20",),
    "kAsEPx": (
        "E2Fu + PromE -> PromE_E2Fu",
        "E2Fp + PromE -> PromE_E2Fp",
        "E2Fu + PromA -> PromA_E2Fu",
        "E2Fp + PromA -> PromA_E2Fp",
        "E2Fu + PromE2F -> PromE2F_E2Fu",
        "E2Fp + PromE2F -> PromE2F_E2Fp",
        "E2Fu + PromEmi1 -> PromEmi1_E2Fu",
        "E2Fp + PromEmi1 -> PromEmi1_E2Fp",
        "E2Fu + PromFoxM1 -> PromFoxM1_E2Fu",
        "E2Fp + PromFoxM1 -> PromFoxM1_E2Fp",
    ),
    "kDiEPx": (
        "PromE_E2Fu -> E2Fu + PromE",
        "PromE_E2Fp -> E2Fp + PromE",
        "PromA_E2Fu -> E2Fu + PromA",
        "PromA_E2Fp -> E2Fp + PromA",
        "PromE2F_E2Fu -> E2Fu + PromE2F",
        "PromE2F_E2Fp -> E2Fp + PromE2F",
        "PromEmi1_E2Fu -> E2Fu + PromEmi1",
        "PromEmi1_E2Fp -> E2Fp + PromEmi1",
        "PromFoxM1_E2Fu -> E2Fu + PromFoxM1",
        "PromFoxM1_E2Fp -> E2Fp + PromFoxM1",
    ),
    "kAsTP53PCDKN1A": ("p53 + Promp21 -> Promp21_p53",),
    "kAsFOXOPCDKN1B": ("FoxO + Promp27 -> Promp27_FoxO",),
    "kDiTP53PCDKN1A": ("Promp21_p53 -> p53 + Promp21",),
    "kDiFOXOPCDKN1B": ("Promp27_FoxO -> FoxO + Promp27",),
}
CYTOPLASMIC_RULES = {
    "kSyE2f1": (" -> E2Fu",),
    "kSyCe1": (" -> CycE",),
    "kSyFox1": (" -> FoxM1u",),
    "kSyCa1": (" -> CycA",),
    "kSyCb1": (" -> CycBu",),
    "kSyCdc_1": (" -> Cdc20",),
    "kSyEmi1": (" -> Emi1u",),
    "kSySkp2": (" -> Skp2",),
    "kSyCDKN1A_1": (" -> p21u",),
    "kSyCDKN1B_1": (" -> p27u",),
}
# (rate constant, promoter complex in the nucleus, the protein it makes in the cytoplasm)
TRANSLATION = (
    ("kSyCDKN1A_2", "Promp21_p53", "p21u"),
    ("kSyCDKN1B_2", "Promp27_FoxO", "p27u"),
    ("kSyCa2", "PromA_E2Fp", "CycA"),
    ("kSyCa2", "PromA_E2Fu", "CycA"),
    ("kSyCb2", "PromB_FoxM1p", "CycBu"),
    ("kSyCdc_2", "PromC20_FoxM1p", "Cdc20"),
    ("kSyCe2", "PromE_E2Fp", "CycE"),
    ("kSyCe2", "PromE_E2Fu", "CycE"),
    ("kSyE2f2", "PromE2F_E2Fp", "E2Fu"),
    ("kSyE2f2", "PromE2F_E2Fu", "E2Fu"),
    ("kSyEmi2", "PromEmi1_E2Fp", "Emi1u"),
    ("kSyEmi2", "PromEmi1_E2Fu", "Emi1u"),
    ("kSyFox2", "PromFoxM1_E2Fp", "FoxM1u"),
    ("kSyFox2", "PromFoxM1_E2Fu", "FoxM1u"),
)
# (protein, offset, scale, the species that carry it in both compartments, those that carry it in the nucleus only)
PROTEINS = (
    ("cycA", "oCCNA", "sCCNA", ("CycA", "CycA_p21u", "CycA_p27u", "CycA_p27p"), ()),
    ("cycB1", "oCCNB", "sCCNB", ("CycBu", "CycBp", "CycBu_p21u", "CycBp_p21u"), ()),
    ("cycE", "oCCNE", "sCCNE", ("CycE", "CycE_p21u", "CycE_p27u", "CycE_p27p"), ()),
    ("E2F1", "oE2F", "sE2F", ("E2Fu", "E2Fp", "E2Fu_Rbu", "E2Fp_Rbu"), ("PromE_E2Fu", "PromA_E2Fu", "PromE2F_E2Fu", "PromEmi1_E2Fu", "PromFoxM1_E2Fu")),
    ("pRB", "oRB1_pSer807Ser811", "sRB1_pSer807Ser811", ("Rbp",), ()),
    ("Skp2", "oSKP2", "sSKP2", ("Skp2",), ()),
    ("p21", "oCDKN1A", "sCDKN1A", ("p21u", "CycA_p21u", "CycE_p21u", "CycBu_p21u", "CycBp_p21u", "p21p"), ()),
    ("p27", "oCDKN1B", "sCDKN1B", ("p27u", "CycA_p27u", "CycE_p27u", "p27p", "CycA_p27p", "CycE_p27p"), ()),
)


def mangle(sbml_name):
    """The SBML's species name as it appears in a rate constant's name: a number between underscores loses the one before it (``RB1_1_Ser332u_`` -> ``RB11_Ser332u_``)."""
    return re.sub(r"_(\d+)(?=_)", r"\1", sbml_name)


def ic_parameter(alias, compartment):
    """PEtab's parameter for the initial amount of a species in a compartment: ``ic_wt_<compartment>__<SBML name>``."""
    return f"ic_wt_{compartment}__{SPECIES[alias][0]}"


def species_ids():
    """(alias, compartment, species id) of every species of the model."""
    out = []
    for alias, (_, where) in SPECIES.items():
        for comp in ("Cyt", "Nuc") if where == "CN" else ("Nuc",) if where == "N" else ("Num",):
            out.append((alias, comp, f"{alias}_{comp}"))
    return out


def side(items):
    """Antimony terms for one side of a reaction: a species that appears twice is one term with a stoichiometry."""
    counts = {}
    for s in items:
        counts[s] = counts.get(s, 0) + 1
    return [s if n == 1 else f"{n} {s}" for s, n in counts.items()]


def comp_of(species_id):
    return species_id.rsplit("_", 1)[1]


def parse(text, comp):
    """"A + B -> C + D" in one compartment: the species ids of the two sides."""
    left, right = (part.strip() for part in text.split("->"))
    return ([f"{a.strip()}_{comp}" for a in left.split("+")] if left else [],
            [f"{a.strip()}_{comp}" for a in right.split("+")] if right else [])


class CellCycle_Lang_PLOSComputBiol2024(PyAntiGenModule):
    """The 663 reactions: the two compartments' copies of the mirrored rules, the nucleus-only and cytoplasm-only ones, translation and nuclear transport."""

    def build(self):
        def rxn(name, reactants, products, k, comp):
            """The SBML's rate ``k * reactants * V_comp``. The engine divides every species by its own compartment's volume, so the volumes are put back."""
            volume = f"V_{comp}" + "".join(f" * V_{comp_of(s)}" for s in reactants)
            rate = " * ".join([k, *reactants]) + f" * {volume}"
            self.add_reaction(name, side(reactants), side(products), "custom", rate)

        for comp in CELL_COMPARTMENTS:
            for k, texts in RULES.items():
                for i, text in enumerate(texts):
                    rxn(f"{k}_{i}_{comp}", *parse(text, comp), k, comp)
        for k, texts in NUCLEAR_RULES.items():
            for i, text in enumerate(texts):
                rxn(f"{k}_N{i}_Nuc", *parse(text, "Nuc"), k, "Nuc")
        for k, texts in CYTOPLASMIC_RULES.items():
            for i, text in enumerate(texts):
                rxn(f"{k}_C{i}_Cyt", *parse(text, "Cyt"), k, "Cyt")
        for k, complex_, protein in TRANSLATION:
            rxn(f"{k}_{complex_}", [f"{complex_}_Nuc"], [f"{protein}_Cyt", f"{complex_}_Nuc"], k, "Nuc")
        # the nuclear pore: NUP carries each of the 50 shuttling species across, in both directions (its own compartment, ``Num``, is the SBML's rate factor)
        for alias, (sbml, where) in SPECIES.items():
            if where == "CN":
                m = mangle(sbml)
                rxn(f"import_{alias}", [f"{alias}_Cyt", "NUP_Num"], [f"NUP_Num", f"{alias}_Nuc"], f"kImIm{m}_1", "Num")
                rxn(f"export_{alias}", ["NUP_Num", f"{alias}_Nuc"], [f"{alias}_Cyt", "NUP_Num"], f"kExIm{m}_1", "Num")


class Observables_Lang_PLOSComputBiol2024(PyAntiGenModule):
    """PEtab's 16 observables (8 proteins in the nucleus and in the cytoplasm) and the sigma of each."""

    def build(self):
        for comp, tag in (("Nuc", "nuc"), ("Cyt", "cyt")):
            for protein, offset, scale, aliases, nuclear_only in PROTEINS:
                name = f"obs_{protein}__{tag}_median"
                carriers = aliases + (nuclear_only if comp == "Nuc" else ())
                self.add_rule(f"{name} := {offset} + {scale} * (" + " + ".join(f"{a}_{comp}" for a in carriers) + ")")
                self.add_rule(f"noise_{name} := noiseParameter1 + noiseParameter2_{protein}_{tag} * {name}")
