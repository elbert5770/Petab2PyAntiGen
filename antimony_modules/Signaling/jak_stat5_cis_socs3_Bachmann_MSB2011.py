"""Epo-induced JAK2 / STAT5 signalling with the negative feedbacks of CIS and SOCS3, in BaF3 cells (Bachmann et al., Mol Syst Biol 2011; PEtab id Bachmann_MSB2011).

Twenty-five species in two compartments, the cytosol (volume 0.4) and the nucleus (0.275); the amounts are the concentrations times the volume, every rate law below is a rate of change of an amount
(the SBML's ``cyt * ...`` factor is ``V_Cyt`` here) and a species in a rate law is its concentration.

    receptor    EpoRJAK2 -> EpoRpJAK2                     Epo * JAK2ActEpo, slowed by SOCS3 (``1 + SOCS3 * SOCS3Inh / SOCS3Eqc``)
                EpoRpJAK2 -> p1EpoRpJAK2, p2EpoRpJAK2     phosphorylation of the first or the second tyrosine (p2: slowed by CIS bound to the receptor as well)
                p1 / p2 -> p12EpoRpJAK2                   the second phosphorylation
                every phospho form -> EpoRJAK2            dephosphorylation by active SHP1 (``JAK2EpoRDeaSHP1 * SHP1Act / init_SHP1``)
                EpoRJAK2_CIS -> (nothing)                 receptor-bound CIS removed with the doubly and singly (p1) phosphorylated receptors
    SHP1        SHP1 <-> SHP1Act                          activated by the phosphorylated receptors, deactivated at SHP1Dea
    STAT5       STAT5 -> pSTAT5 (two ways)                by phosphorylated JAK2, and by the receptor (p1, p12 squared), both slowed by SOCS3 (and the second by CIS)
                pSTAT5 -> npSTAT5 -> STAT5                import and export
    CIS         npSTAT5 -> CISnRNA1 -> ... -> CISnRNA5 -> CISRNA -> CIS    transcription (blocked by actinomycin D: ``ActD`` = 0), five delay steps, translation
    SOCS3       the same chain for SOCS3                  with its own constants

The conditions (36) are 0 / 1 switches and numbers, not names of parameters: ``ActD`` (the transcription inhibitor), ``CISoe`` and ``SOCS3oe`` (the over-expression of CIS and SOCS3, a constant
synthesis), ``Epo`` and the starting multipliers ``init_CIS_multiplier``, ``init_SOCS3_multiplier``, ``init_SHP1_multiplier`` and the starting receptor-bound CIS ``init_EpoRJAK2_CIS``. They are plain
model parameters that ``Update_parameters`` sets for each replicate. The initial concentrations are expressions of the estimated parameters (``init_EpoRJAK2``, ``init_SHP1``, ``init_STAT5``,
``CISEqc * CISEqcOE``...) in ``_InitialConditions.csv``.

PEtab's 20 observables are scaled, offset readouts of species (Western blots, qPCR), each series (one blot or one experiment, an offset and a scale of its own) a rule here:
``observable_<observable>_<series>``, on a log10 scale (all but ``pSTAT5B_rel``): the rule is the log10 of PEtab's formula and the data file holds the log10 of the measurements. The noise of
``pSTAT5_au`` and ``tSTAT5_au`` is the fitted ``sd_STAT5_au`` (plus ``sd_pSTAT5_socs3oe`` in the SOCS3 over-expression condition), the model's own rule ``noise_<series>``; every other observable has
a noise parameter that the engine profiles.
"""
from pyantigen.generate.module_base import PyAntiGenModule

CYT = "Cyt"
NUC = "Nuc"

# PEtab's observables: a rule per (observable, series). The first element says whether the readout has an offset ("a": offset and scale, "s": scale only, "-": neither).
# Scale and offset parameters are named after the series: ``offset_<name>_<series>``, ``scale_<name>_<series>``.
PEPOR_SERIES = ["long", "cisoe_pepor", "socs3oe", "shp1oe", "dr7", "dr30", "actd", "fine", "cisoe"]
PJAK2_SERIES = ["long", "socs3oe", "shp1oe", "dr7", "dr30", "actd", "fine", "cisoe"]
PSTAT5_SERIES = ["long", "socs3oe", "shp1oe", "actd", "cisoe"]            # and dr10, which has no offset
TSTAT5_SERIES = ["long", "shp1oe", "actd"]
CIS_SERIES = ["long", "socs3oe", "shp1oe", "actd", "cisoe"]
SOCS3_SERIES = ["long", "socs3oe", "cisoe"]


def _c(x, comp=CYT):
    """The concentration of a species, for the rules."""
    return f"({x}_{comp} / V_{comp})"


def observable_table():
    """[(rule name, PEtab observable id, formula, noise rule or None)] of every series; the formula is the log10 argument except for ``pSTAT5B_rel`` (linear)."""
    cis, socs3 = _c("CIS"), _c("SOCS3")
    shp1 = f"({_c('SHP1')} + {_c('SHP1Act')})"
    stat5 = f"({_c('STAT5')} + {_c('pSTAT5')})"
    receptor = f"({_c('p12EpoRpJAK2')} + {_c('p1EpoRpJAK2')} + {_c('p2EpoRpJAK2')})"
    jak2 = f"({_c('EpoRpJAK2')} + {_c('p12EpoRpJAK2')} + {_c('p1EpoRpJAK2')} + {_c('p2EpoRpJAK2')})"
    rows = []

    def add(obs, series, formula, noise=None):
        rows.append((f"observable_{obs}_{series}" if series else f"observable_{obs}", f"observable_{obs}", formula, noise))

    for fold in "ABC":
        add("CISRNA_fold" + fold, "", f"{_c('CISRNA')} * scale_CISRNA_fold{fold} / CISRNAEqc + 1")
        add("SOCS3RNA_fold" + fold, "", f"{_c('SOCS3RNA')} * scale_SOCS3RNA_fold{fold} / SOCS3RNAEqc + 1")
    add("CIS_abs", "", cis)
    add("SHP1_abs", "", shp1)
    add("SOCS3_abs", "", socs3)
    add("STAT5_abs", "", stat5)
    for s in CIS_SERIES:
        add("CIS_au", s, f"offset_CIS_{s} + {cis} * scale_CIS_{s} / CISEqc")
    add("CIS_au1", "dr90", f"{cis} * scale1_CIS_dr90 / CISEqc")
    add("CIS_au2", "dr90", f"{cis} * scale2_CIS_dr90 / CISEqc")
    for s in SOCS3_SERIES:
        add("SOCS3_au", s, f"offset_SOCS3_{s} + {socs3} * scale_SOCS3_{s} / SOCS3Eqc")
    for s in PEPOR_SERIES:
        add("pEpoR_au", s, f"offset_pEpoR_{s} + scale_pEpoR_{s} * 16 * {receptor} / init_EpoRJAK2")
    for s in PJAK2_SERIES:
        add("pJAK2_au", s, f"offset_pJAK2_{s} + scale_pJAK2_{s} * 2 * {jak2} / init_EpoRJAK2")
    for s in PSTAT5_SERIES:
        extra = " + SOCS3oe * sd_pSTAT5_socs3oe" if s == "socs3oe" else ""
        add("pSTAT5_au", s, f"offset_pSTAT5_{s} + {_c('pSTAT5')} * scale_pSTAT5_{s} / init_STAT5", f"sd_STAT5_au{extra}")
    add("pSTAT5_au", "dr10", f"{_c('pSTAT5')} * scale_pSTAT5_dr10 / init_STAT5", "sd_STAT5_au")
    for s in TSTAT5_SERIES:
        add("tSTAT5_au", s, f"scale_tSTAT5_{s} * {stat5} / init_STAT5", "sd_STAT5_au")
    add("tSHP1_au", "shp1oe", f"scale_SHP1_shp1oe * {shp1} / init_SHP1")
    add("pSTAT5B_rel", "", f"offset_pSTAT5_conc + 100 * {_c('pSTAT5')} / {stat5}")
    return rows


def observable_ids():
    return [name for name, _, _, _ in observable_table()]


def noise_ids():
    """The model's own noise rules ``noise_<observable>`` (the sigma of the series that use them)."""
    return [f"noise_{name}" for name, _, _, noise in observable_table() if noise]


class JakStat5Feedback_Bachmann_MSB2011(PyAntiGenModule):
    """The 36 reactions of the SBML."""

    def build(self):
        C = lambda x: f"{x}_{CYT}"                                                    # noqa: E731
        N = lambda x: f"{x}_{NUC}"                                                    # noqa: E731

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, reactants, products, "custom", rate)

        epor, epor_p, p1, p2, p12 = C("EpoRJAK2"), C("EpoRpJAK2"), C("p1EpoRpJAK2"), C("p2EpoRpJAK2"), C("p12EpoRpJAK2")
        epor_cis, shp1, shp1a, stat5, pstat5, npstat5 = C("EpoRJAK2_CIS"), C("SHP1"), C("SHP1Act"), C("STAT5"), C("pSTAT5"), N("npSTAT5")
        cis, socs3, cisrna, socs3rna = C("CIS"), C("SOCS3"), C("CISRNA"), C("SOCS3RNA")
        slow = f"({socs3} * SOCS3Inh / SOCS3Eqc + 1)"                                  # SOCS3 slows the receptor's and STAT5's activation
        slow_cis = f"(EpoRCISInh * {epor_cis} + 1)"                                    # receptor-bound CIS slows the second phosphorylation
        V = f"V_{CYT} * "

        rxn("EpoRJAK2_phosphorylation", [epor], [epor_p], f"{V}(Epo * {epor} * JAK2ActEpo / {slow})")
        rxn("EpoRpJAK2_dephosphorylation", [epor_p], [epor], f"{V}({epor_p} * JAK2EpoRDeaSHP1 * {shp1a} / init_SHP1)")
        rxn("EpoRpJAK2_to_p1", [epor_p], [p1], f"{V}({epor_p} * EpoRActJAK2 / {slow})")
        rxn("EpoRpJAK2_to_p2", [epor_p], [p2], f"{V}(3 * {epor_p} * EpoRActJAK2 / ({slow} * {slow_cis}))")
        rxn("p1_to_p12", [p1], [p12], f"{V}(3 * EpoRActJAK2 * {p1} / ({slow} * {slow_cis}))")
        rxn("p2_to_p12", [p2], [p12], f"{V}(EpoRActJAK2 * {p2} / {slow})")
        for name, species in (("p1", p1), ("p2", p2), ("p12", p12)):
            rxn(f"{name}_dephosphorylation", [species], [epor], f"{V}(JAK2EpoRDeaSHP1 * {shp1a} * {species} / init_SHP1)")
        rxn("EpoRJAK2_CIS_removal", [epor_cis], [], f"{V}({epor_cis} * EpoRCISRemove * ({p12} + {p1}) / init_EpoRJAK2)")
        rxn("SHP1_activation", [shp1], [shp1a], f"{V}({shp1} * SHP1ActEpoR * ({epor_p} + {p12} + {p1} + {p2}) / init_EpoRJAK2)")
        rxn("SHP1_deactivation", [shp1a], [shp1], f"{V}SHP1Dea * {shp1a}")
        rxn("STAT5_phosphorylation_by_JAK2", [stat5], [pstat5],
            f"{V}({stat5} * STAT5ActJAK2 * ({epor_p} + {p12} + {p1} + {p2}) / (init_EpoRJAK2 * {slow}))")
        rxn("STAT5_phosphorylation_by_receptor", [stat5], [pstat5],
            f"{V}({stat5} * STAT5ActEpoR * ({p12} + {p1})^2 / (init_EpoRJAK2^2 * {slow} * ({cis} * CISInh / CISEqc + 1)))")
        rxn("pSTAT5_import", [pstat5], [npstat5], f"{V}STAT5Imp * {pstat5}")
        rxn("npSTAT5_export", [npstat5], [C("STAT5")], f"V_{NUC} * STAT5Exp * {npstat5}")

        # the two genes: transcription (blocked by ActD), five delay steps, degradation of the RNA, translation, degradation of the protein, and the over-expression of the protein
        for gene, rna, protein in (("CIS", cisrna, cis), ("SOCS3", socs3rna, socs3)):
            n = lambda i: N(f"{gene}nRNA{i}")                                          # noqa: E731
            rxn(f"{gene}_transcription", [], [n(1)], f"V_{NUC} * ({gene}RNAEqc * {gene}RNATurn * {npstat5} * ActD / init_STAT5)")
            for i in range(1, 5):
                rxn(f"{gene}nRNA{i}_to_{i + 1}", [n(i)], [n(i + 1)], f"V_{NUC} * {n(i)} * {gene}RNADelay")
            rxn(f"{gene}nRNA5_export", [n(5)], [rna], f"V_{NUC} * {n(5)} * {gene}RNADelay")
            rxn(f"{gene}RNA_degradation", [rna], [], f"{V}{rna} * {gene}RNATurn")
            rxn(f"{gene}_translation", [], [protein], f"{V}({rna} * {gene}Eqc * {gene}Turn / {gene}RNAEqc)")
            rxn(f"{gene}_degradation", [protein], [], f"{V}{protein} * {gene}Turn")
        rxn("CIS_overexpression", [], [cis], f"{V}CISEqc * CISTurn * CISEqcOE * CISoe")
        rxn("SOCS3_overexpression", [], [socs3], f"{V}SOCS3oe * SOCS3Eqc * SOCS3Turn * SOCS3EqcOE")


class Observables_Bachmann_MSB2011(PyAntiGenModule):
    """PEtab's scaled readouts, one rule per series (log10 of the formula, except ``pSTAT5B_rel``), and the noise rules of the fitted noise parameters."""

    def build(self):
        for name, obs, formula, noise in observable_table():
            self.add_rule(f"{name} := {formula}" if obs == "observable_pSTAT5B_rel" else f"{name} := log10({formula})")
            if noise:
                self.add_rule(f"noise_{name} := {noise}")
