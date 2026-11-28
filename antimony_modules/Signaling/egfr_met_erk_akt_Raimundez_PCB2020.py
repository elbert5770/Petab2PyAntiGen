"""EGFR and MET signalling to ERK and AKT in two gastric cancer cell lines (Raimundez et al., PLoS Comput Biol 2020).

The cells (MKN1 and HS746T, which differs in its MET expression) are followed in full or hunger medium after EGF and/or the antibody cetuximab:

    EGFR  <-> EGFR_EGF -> EGFR_EGF_2 -> pEGFR_EGF_2 -> pEGFR_EGF_2_i -> 2 EGFR     EGF binding, dimerization, phosphorylation, internalisation, recycling
    EGFR  <-> EGFR_CET                                                              cetuximab binding
    MMET -> MMET_2 -> pMMET_2 -> pMMET_2_i -> 2 MMET                                 MET dimerization and phosphorylation (ligand-independent)
    EGFR + MMET -> MMET_EGFR -> pMMET_pEGFR -> pMMET_pEGFR_i -> EGFR + MMET          EGFR-MET heterodimer
    pEGFR_EGF_2, pMMET_2, pMMET_pEGFR (and their internalised forms) -> RAS_GTP -> pMAPK
                                                                      -> pPI3K / pMPI3K (PI3K, and the MET-bound PI3K of MKN1) -> pAKT

Three phosphorylated families share one chain (phosphorylation, internalisation, recycling and degradation, each scaled by an ``xi_`` factor
for the MET-containing ones). Every parameter that depends on the cell line or the medium is a rule of a base value and the condition's
flags: ``k := k__MKN1 * exp(HS746T * d_k__MKN1_2_HS746T)``, ``total := total__MKN1_fm * exp(HS746T * d_... + hunger_medium * d_..._fm_2_hm)``; the
flags (``HS746T``, ``MKN1``, ``hunger_medium``) are set by each experiment (data/Raimundez_PCB2020_conditions.csv).

The inputs EGF and CET are rules of two levels that an event sets after the pre-equilibration (Modules/Events.py): PEtab's
``piecewise(0, time < 0, 1)`` is that switch. The MET inhibitor is 0 in every condition of the benchmark, so it and the four species and ten
reactions it alone would populate are not here (``test_the_met_inhibitor_is_off_in_every_condition``).

PEtab's observables are a fitted scale ``s_<dataset>`` times a signal (a sum of species); there is one per dataset (79), each a rule here, the scale
an ordinary parameter fitted by its PEtab name.
"""
import re

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"


def sp(name):
    return f"{name}_{COMP}"


# parameters that depend on the cell line only: k := k__MKN1 * exp(HS746T * d_k__MKN1_2_HS746T)
CELL_LINE_RATES = ("kimp_pEGFR_EGF_2", "kdeg_pEGFR_EGF_2_i", "kdeg_membran", "kexp_pEGFR_EGF_2_i", "ka_RAS__basal", "ka_RAS__pEGFR_EGF_2",
                   "ki_RAS", "ka_MAPK", "ka_AKT", "ki_AKT", "ki_PI3K")

# species that degrade at the membrane rate
MEMBRANE_DEGRADED = ("EGFR", "EGFR_CET", "EGFR_EGF", "EGFR_EGF_2", "MMET", "MMET_2", "MMET_EGFR")

# the three phosphorylated dimer families: (unphosphorylated, phosphorylated, internalised, phosphorylation rate, xi factors for
# phosphorylation / internalisation / recycling / degradation, what recycling returns)
FAMILIES = (
    ("EGFR_EGF_2", "pEGFR_EGF_2", "pEGFR_EGF_2_i", "kpho_EGFR_EGF", ("", "", "", ""), ["EGFR", "EGFR"]),
    ("MMET_2", "pMMET_2", "pMMET_2_i", "kpho_MMET", ("xi_kpho_MMET", "xi_kimp_pMMET_2", "xi_kexp_pMMET_2_i", "xi_kdeg_pMMET_2_i"), ["MMET", "MMET"]),
    ("MMET_EGFR", "pMMET_pEGFR", "pMMET_pEGFR_i", "kpho_MMET_EGFR",
     ("xi_kpho_MMET_EGFR", "xi_kimp_pMMET_pEGFR", "xi_kexp_pMMET_pEGFR_i", "xi_kdeg_pMMET_pEGFR_i"), ["EGFR", "MMET"]),
)

# the six phosphorylated species that activate RAS and PI3K, with the xi factor of their family (the EGFR ones have none)
ACTIVATORS = (("pEGFR_EGF_2", ""), ("pEGFR_EGF_2_i", ""),
              ("pMMET_pEGFR", "xi_ka_{}_pMMET_pEGFR"), ("pMMET_pEGFR_i", "xi_ka_{}_pMMET_pEGFR"),
              ("pMMET_2", "xi_ka_{}_pMMET_2"), ("pMMET_2_i", "xi_ka_{}_pMMET_2"))


def product(*factors):
    return " * ".join(f for f in factors if f)


class EgfrMetSignaling_Raimundez_PCB2020(PyAntiGenModule):
    """The 57 reactions and the rules of the cell line, the medium and the inputs."""

    def build(self):
        c = sp

        def rxn(name, reactants, products, rate_type, rate):
            self.add_reaction(name, " + ".join(f"[{c(s)}]" for s in reactants) if isinstance(reactants, (list, tuple)) else (f"[{c(reactants)}]" if reactants else ""),
                              " + ".join(f"[{c(s)}]" for s in products) if isinstance(products, (list, tuple)) else (f"[{c(products)}]" if products else ""),
                              rate_type, rate)

        # --- EGFR: synthesis, ligands, dimer
        rxn("EGFR_synthesis", "", "EGFR", "MA", "ksyn_EGFR")
        rxn("CET_binding", ["EGFR"], ["EGFR_CET"], "MA", "CET * kbin_EGFR_CET")
        rxn("CET_release", ["EGFR_CET"], ["EGFR"], "MA", "KD_EGFR_CET * kbin_EGFR_CET")
        rxn("EGF_binding", ["EGFR"], ["EGFR_EGF"], "MA", "EGF * kbin_EGFR_EGF")
        rxn("EGF_release", ["EGFR_EGF"], ["EGFR"], "MA", "KD_EGFR_EGF * kbin_EGFR_EGF")
        rxn("EGFR_EGF_dimerization", ["EGFR_EGF", "EGFR_EGF"], ["EGFR_EGF_2"], "MA", "kdim_EGFR_EGF")
        # --- MET: synthesis, dimerization (alone and with EGFR)
        rxn("MET_synthesis", "", "MMET", "MA", "ksyn_MMET")
        rxn("MET_dimerization", ["MMET", "MMET"], ["MMET_2"], "MA", "kdim_MMET * xi_kdim_MMET")
        rxn("MET_EGFR_dimerization", ["EGFR", "MMET"], ["MMET_EGFR"], "MA", "kdim_MMET_EGFR * xi_kdim_MMET_EGFR")
        for species in MEMBRANE_DEGRADED:
            rxn(f"{species}_degradation", species, "", "MA", "kdeg_membran")
        # --- the three dimer families: phosphorylation, internalisation, recycling, degradation
        for dimer, phospho, internal, kpho, (x_pho, x_imp, x_exp, x_deg), returned in FAMILIES:
            rxn(f"{dimer}_phosphorylation", dimer, phospho, "MA", product(kpho, x_pho))
            rxn(f"{phospho}_internalisation", phospho, internal, "MA", product("kimp_pEGFR_EGF_2", x_imp))
            rxn(f"{internal}_recycling", internal, returned, "MA", product("kexp_pEGFR_EGF_2_i", x_exp))
            rxn(f"{internal}_degradation", internal, "", "MA", product("kdeg_pEGFR_EGF_2_i", x_deg))
        # --- RAS, MAPK
        rxn("RAS_activation_basal", "", "RAS_GTP", "custom", "-ka_RAS__basal * (RAS_GTP_Cyt - RAS_total)")
        for source, xi in ACTIVATORS:
            rxn(f"RAS_activation_by_{source}", "", "RAS_GTP", "custom",
                product("-ka_RAS__pEGFR_EGF_2", f"{source}_{COMP}", xi.format("RAS") if xi else "") + " * (RAS_GTP_Cyt - RAS_total)")
        rxn("RAS_inactivation", "RAS_GTP", "", "MA", "ki_RAS")
        rxn("MAPK_activation", "", "pMAPK", "custom", "RAS_GTP_Cyt * ka_MAPK * (MAPK_total - pMAPK_Cyt)")
        rxn("MAPK_inactivation", "pMAPK", "", "MA", "ki_MAPK")
        # --- PI3K (HS746T) and the MET-bound PI3K (MKN1), AKT
        for kinase, total, xi_off in (("pPI3K", "PI3K_total", ""), ("pMPI3K", "MPI3K_total", "xi_ki_MPI3K")):
            rxn(f"{kinase}_activation_basal", "", kinase, "custom", f"ka_PI3K__basal * ({total} - {kinase}_{COMP})")
            for source, xi in ACTIVATORS:
                rxn(f"{kinase}_activation_by_{source}", "", kinase, "custom",
                    product("ka_PI3K__pEGFR_EGF_2", f"{source}_{COMP}", xi.format("PI3K") if xi else "") + f" * ({total} - {kinase}_{COMP})")
            rxn(f"{kinase}_inactivation", kinase, "", "MA", product("ki_PI3K", xi_off))
        for kinase in ("pPI3K", "pMPI3K"):
            rxn(f"AKT_activation_by_{kinase}", "", "pAKT", "custom", f"ka_AKT * {kinase}_{COMP} * (AKT_total - pAKT_Cyt)")
        rxn("AKT_inactivation", "pAKT", "", "MA", "ki_AKT")

        # --- cell line and medium: a base value and the condition's flags
        for k in CELL_LINE_RATES:
            self.add_rule(f"{k} := {k}__MKN1 * exp(HS746T * d_{k}__MKN1_2_HS746T)")
        self.add_rule("ksyn_MMET := HS746T * ksyn_MMET__HS746T_fm * exp(d_ksyn_MMET__fm_2_hm * hunger_medium)")
        self.add_rule("ksyn_EGFR := ksyn_EGFR__MKN1_fm * relative_ksyn_EGFR * exp(HS746T * d_ksyn_EGFR__MKN1_2_HS746T + d_ksyn_EGFR__fm_2_hm * hunger_medium)")
        for total in ("RAS", "MAPK", "AKT"):
            self.add_rule(f"{total}_total := {total}total__MKN1_fm * exp(HS746T * d_{total}total__MKN1_2_HS746T + d_{total}total__fm_2_hm * hunger_medium)")
        self.add_rule("PI3K_total := HS746T * PI3Ktotal__HS746T_fm * exp(d_PI3Ktotal__fm_2_hm * hunger_medium)")
        self.add_rule("MPI3K_total := MKN1 * MPI3Ktotal__MKN1_fm * exp(d_MPI3Ktotal__fm_2_hm * hunger_medium)")
        # --- the inputs: two levels that an event sets after the pre-equilibration
        self.add_rule("EGF := 0.161 * EGF_level")
        self.add_rule("CET := 6.86 * CET_level")


# PEtab's 79 observables: a signal times the fitted scale s_<dataset>; the datasets of each signal
SIGNALS = {
    "EGFR": "EGFR + EGFR_EGF + EGFR_CET + 2 * EGFR_EGF_2 + MMET_EGFR + 2 * pEGFR_EGF_2 + 2 * pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i",
    "MMET": "MMET + 2 * MMET_2 + MMET_EGFR + 2 * pMMET_2 + 2 * pMMET_2_i + pMMET_pEGFR + pMMET_pEGFR_i",
    "pEGFR": "2 * pEGFR_EGF_2 + 2 * pEGFR_EGF_2_i + pMMET_pEGFR + pMMET_pEGFR_i",
    "pMAPK": "pMAPK",
    "pAKT": "pAKT",
}
FM = ("1min", "3min", "15min", "240min")                  # the four time points of the time-course datasets
DATASETS = {
    "EGFR": ["ID10_HS746T_FM_EGF_CET", "ID10_HS746T_FM_EGF", "ID12_MKN1_FM_HM", "ID3_HS746T_FM", "ID3_MKN1_FM", "ID4_HS746T_HM_3min", "ID4_MKN1_HM_3min"],
    "MMET": ["ID10_HS746T_FM_EGF_CET", "ID10_HS746T_FM_EGF"],
    "pEGFR": (["ID10_HS746T_FM_EGF_CET", "ID10_HS746T_FM_EGF", "ID12_MKN1_FM_HM", "ID2_HS746T_HM", "ID2_MKN1_HM", "ID3_HS746T_FM", "ID3_MKN1_FM",
               "ID4_HS746T_HM_3min", "ID4_MKN1_HM_3min"]
              + [f"{d}_{t}" for d in ("ID5_MKN1_FM", "ID6_MKN1_HM", "ID7_HS746T_FM", "ID8_HS746T_HM") for t in FM]
              + ["ID9_HS746T_FM", "ID9_HS746T_HM_30EGF", "ID9_HS746T_HM_5EGF", "ID9b_MKN1_HM_1EGF", "ID9b_MKN1_HM_5EGF"]),
    "pMAPK": (["ID10_HS746T_FM_EGF_CET", "ID10_HS746T_FM_EGF", "ID12_MKN1_FM_HM", "ID2_HS746T_HM", "ID2_MKN1_HM"]
              + [f"{d}_{t}" for d in ("ID5_MKN1_FM", "ID7_HS746T_FM", "ID8_HS746T_HM") for t in FM]
              + ["ID9_HS746T_FM", "ID9_HS746T_HM_30EGF", "ID9_HS746T_HM_5EGF", "ID9b_MKN1_HM_1EGF", "ID9b_MKN1_HM_5EGF"]),
    "pAKT": (["ID12_MKN1_FM_HM", "ID2_HS746T_HM", "ID2_MKN1_HM"]
             + [f"{d}_{t}" for d in ("ID5_MKN1_FM", "ID7_HS746T_FM", "ID8_HS746T_HM") for t in FM]
             + ["ID9_HS746T_FM", "ID9_HS746T_HM_30EGF", "ID9_HS746T_HM_5EGF"]),
}


def observable_ids():
    """PEtab's observable ids, ``<signal>_<dataset>``."""
    return [f"{signal}_{dataset}" for signal, datasets in DATASETS.items() for dataset in datasets]


class Observables_Raimundez_PCB2020(PyAntiGenModule):
    """One rule per dataset: its fitted scale times the signal (the signals are sums of species)."""

    def build(self):
        for signal, expression in SIGNALS.items():
            self.add_rule(f"signal_{signal} := {_suffix(expression)}")
        for signal, datasets in DATASETS.items():
            for dataset in datasets:
                self.add_rule(f"{signal}_{dataset} := s_{signal}_{dataset} * signal_{signal}")


def _suffix(expression):
    """``"2 * pEGFR_EGF_2 + EGFR"`` -> ``"2 * pEGFR_EGF_2_Cyt + EGFR_Cyt"``: the species of a signal written without their compartment."""
    return re.sub(r"\b([A-Za-z][A-Za-z0-9_]*)\b", lambda m: f"{m.group(1)}_{COMP}", expression)
