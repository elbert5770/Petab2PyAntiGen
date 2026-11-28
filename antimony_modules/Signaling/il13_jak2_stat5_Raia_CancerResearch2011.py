"""IL-13 signalling through JAK2 and STAT5 to SOCS3 and PD-L1 (CD274) in glioblastoma cells (Raia et al., Cancer Res 2011).

IL-13 binds the receptor ``Rec`` (and the decoy receptor ``DecoyR``), which is internalised and recycled; the bound, phosphorylated receptor
``p_IL13_Rec`` activates JAK2, pJAK2 activates STAT5, pSTAT5 drives the transcription of SOCS3 and CD274 (PD-L1), and SOCS3 feeds back by
inhibiting the phosphorylation of JAK2:

    Rec <-> Rec_i                              internalisation and recycling
    Rec -> IL13_Rec -> p_IL13_Rec -> p_IL13_Rec_i -> .      IL-13 binding, phosphorylation (by pJAK2), internalisation, degradation
    JAK2 -> pJAK2 (by IL13_Rec or p_IL13_Rec, inhibited by SOCS3)           and back (dephosphorylation)
    STAT5 -> pSTAT5 (by pJAK2)                                              and back
    pSTAT5 -> SOCS3mRNA -> SOCS3,   pSTAT5 -> CD274mRNA                     transcription (nucleus), translation, degradation

The SBML states every rate as ``compartment * k * [S] ...`` (an amount per minute from concentrations), so each rate here is that expression
with ``V_Cyt`` or ``V_Nuc`` in front; the engine reads a species in a rate law as its concentration. The cytosol is 100 and the nucleus 10
(arbitrary volume units), which is why the initial amounts are 100 times the SBML's concentrations. IL-13 is not a species: the dose is the
parameter ``il13_level`` that each condition sets (data/Raia_CancerResearch2011_conditions.csv), turned into a concentration by
``IL13_conversion`` (2.265) in the two binding steps. PEtab's 91 in both dephosphorylations is ``dephosphorylation_factor``.

PEtab's observables are species (or sums of species) times a fitted scale ``scaling_<observable>``; each is a rule. Three have no scale (RecSurf,
SOCS3, pSTAT5). Their noise is ``sigma = sd_<observable>_abs + sd_<observable>_rel * y``, both parts estimated: ``sigma_<observable>`` is a second rule of the
model, and the loss reads it as the sigma of every point (``noise_variable``, Modules/Loss_config.py), so the two noise parameters are fitted like any other.
"""
from pyantigen.generate.module_base import PyAntiGenModule

CYT, NUC = "Cyt", "Nuc"


def sp(name, comp=CYT):
    return f"{name}_{comp}"


class Il13Signaling_Raia_CancerResearch2011(PyAntiGenModule):
    """The 16 reactions."""

    def build(self):
        def rxn(name, reactants, products, rate):                  # "v_": a reaction may not be named like a parameter (STAT5_phosphorylation ...)
            self.add_reaction(f"v_{name}", " + ".join(f"[{s}]" for s in reactants), " + ".join(f"[{s}]" for s in products), "custom", rate)

        c = sp
        Rec, Rec_i, IL13_Rec, p_Rec, p_Rec_i = (c(s) for s in ("Rec", "Rec_i", "IL13_Rec", "p_IL13_Rec", "p_IL13_Rec_i"))
        JAK2, pJAK2, STAT5, pSTAT5, SOCS3 = (c(s) for s in ("JAK2", "pJAK2", "STAT5", "pSTAT5", "SOCS3"))
        DecoyR, IL13_DecoyR = c("DecoyR"), c("IL13_DecoyR")

        # --- receptor: IL-13 binding (the decoy receptor binds it alike), trafficking, phosphorylation by pJAK2
        for free, bound, k in ((Rec, IL13_Rec, "Kon_IL13Rec"), (DecoyR, IL13_DecoyR, "DecoyR_binding")):
            rxn(f"IL13_binding_{free.split('_')[0]}", [free], [bound], f"V_Cyt * IL13_conversion * il13_level * {k} * {free}")
        rxn("Rec_internalisation", [Rec], [Rec_i], f"V_Cyt * Rec_intern * {Rec}")
        rxn("Rec_recycling", [Rec_i], [Rec], f"V_Cyt * Rec_recycle * {Rec_i}")
        rxn("Rec_phosphorylation", [IL13_Rec], [p_Rec], f"V_Cyt * Rec_phosphorylation * {IL13_Rec} * {pJAK2}")
        rxn("pRec_internalisation", [p_Rec], [p_Rec_i], f"V_Cyt * pRec_intern * {p_Rec}")
        rxn("pRec_degradation", [p_Rec_i], [], f"V_Cyt * pRec_degradation * {p_Rec_i}")
        # --- JAK2 is phosphorylated by the bound receptor, phosphorylated or not, and SOCS3 inhibits it
        for source in (IL13_Rec, p_Rec):
            rxn(f"JAK2_phosphorylation_by_{source.rsplit('_', 1)[0]}", [JAK2], [pJAK2],
                f"V_Cyt * {source} * {JAK2} * JAK2_phosphorylation / (JAK2_p_inhibition * {SOCS3} + 1)")
        # --- dephosphorylation of JAK2 and STAT5; STAT5 is phosphorylated by pJAK2
        rxn("pJAK2_dephosphorylation", [pJAK2], [JAK2], f"V_Cyt * dephosphorylation_factor * {pJAK2} * pJAK2_dephosphorylation")
        rxn("STAT5_phosphorylation", [STAT5], [pSTAT5], f"V_Cyt * {STAT5} * STAT5_phosphorylation * {pJAK2}")
        rxn("pSTAT5_dephosphorylation", [pSTAT5], [STAT5], f"V_Cyt * dephosphorylation_factor * {pSTAT5} * pSTAT5_dephosphorylation")
        # --- transcription by pSTAT5 (nucleus), SOCS3 translation (saturating in its mRNA) and degradation
        for mrna in ("SOCS3mRNA", "CD274mRNA"):
            rxn(f"{mrna}_production", [], [c(mrna, NUC)], f"V_Nuc * {mrna}_production * {pSTAT5}")
        mrna = c("SOCS3mRNA", NUC)
        rxn("SOCS3_translation", [], [SOCS3], f"V_Cyt * ({mrna} * SOCS3_translation / ({mrna} + SOCS3_accumulation))")
        rxn("SOCS3_degradation", [SOCS3], [], f"V_Cyt * {SOCS3} * SOCS3_degradation")


# PEtab's observables: (id, signal, scale); a signal is a sum of species, the scale a fitted parameter (None: measured as it is).
OBSERVABLES = (
    ("observable_CD274mRNA", [("CD274mRNA", NUC)], "scaling_CD274mRNA"),
    ("observable_IL13_cell", [("IL13_Rec", CYT), ("IL13_DecoyR", CYT), ("p_IL13_Rec", CYT), ("p_IL13_Rec_i", CYT)], "scaling_IL13_cell"),
    ("observable_RecSurf", [("IL13_Rec", CYT), ("Rec", CYT), ("p_IL13_Rec", CYT)], None),
    ("observable_SOCS3", [("SOCS3", CYT)], None),
    ("observable_SOCS3mRNA", [("SOCS3mRNA", NUC)], "scaling_SOCS3mRNA"),
    ("observable_pIL4Ra", [("p_IL13_Rec", CYT), ("p_IL13_Rec_i", CYT)], "scaling_pIL4Ra"),
    ("observable_pJAK2", [("pJAK2", CYT)], "scaling_pJAK2"),
    ("observable_pSTAT5", [("pSTAT5", CYT)], None),
)


def observable_ids():
    return [o for o, _, _ in OBSERVABLES]


def noise_parameters():
    """PEtab's 16 estimated noise parameters, ``sd_<observable>_abs`` and ``sd_<observable>_rel`` (the observable id without ``observable_``)."""
    return [f"sd_{o.removeprefix('observable_')}_{part}" for o in observable_ids() for part in ("abs", "rel")]


class Observables_Raia_CancerResearch2011(PyAntiGenModule):
    """PEtab's eight observables, as rules (concentrations, times a fitted scale), and the sigma of each: ``sd_abs + sd_rel * observable``. A species
    named in a rule is an amount (it is substance-only), so each is divided by its compartment's volume: in a rate law the engine does that, in a rule
    it does not."""

    def build(self):
        for obs, signal, scale in OBSERVABLES:
            total = " + ".join(f"{sp(*s)} / V_{s[1]}" for s in signal)
            self.add_rule(f"{obs} := {scale} * ({total})" if scale else f"{obs} := {total}")
            name = obs.removeprefix("observable_")
            self.add_rule(f"sigma_{obs} := sd_{name}_abs + sd_{name}_rel * {obs}")
