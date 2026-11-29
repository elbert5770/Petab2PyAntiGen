"""TGF-beta signalling through SMAD2, SMAD3 and SMAD4 to twelve target genes in hepatocytes (Lucarelli et al., Cell Systems 2018).

TGF-beta binds and activates the receptor (``TGFb + Rec -> TGFb_pRec``, which then degrades). The active receptor phosphorylates the monomers SMAD2 and SMAD3
(``S2 -> ppS2``; ``ppS2 -> pS2`` and ``pS2 -> S2`` are the two dephosphorylation steps), and the phosphorylated ones form trimeric complexes with each other and
with SMAD4 (``S4``), which dephosphorylate one subunit at a time and fall apart. A trimer is named by its three subunits (``ppS2_ppS3_S4``). The complexes
``ppS2_S4_S4``, ``ppS2_ppS3_S4`` and ``ppS2_ppS3_ppS3`` drive twelve genes (``geneA`` ... ``geneL``), each with the same two reactions: a production that saturates
in the three complexes (``turn``, ``act1..3``, ``inh1..3``) and a first-order turnover.

The SBML has eleven trimers. PEtab fixes at 0 (estimate = 0, nominal 0) the rate constants that form eight of them (``khomo2``, ``khomo3``, ``khomo4``, ``k_223``,
``k_224``, ``k_334``, ``k_344``, ``k_on_u``) and the dissociation ``kdiss_SS``, and every one of them starts at 0, so ``ppS2_ppS2_ppS2``, ``ppS3_ppS3_ppS3``, ``S4_S4_S4``,
``ppS2_ppS2_ppS3``, ``ppS2_ppS2_S4``, ``ppS3_ppS3_S4``, ``ppS3_S4_S4`` and ``S2_S4_S4`` are never populated: they and their 19 reactions are not in the model
(``tests/test_lucarelli.py`` checks that the SBML keeps all eight at zero). What is left is 25 species and 40 reactions.

The compartment is 13.17 (``V_Cell``), so a species in a rule is an amount: every observable divides by it. PEtab's 65 observables are of four kinds. A **gene
expression** is ``log10(gene + 1e-6)``. ``TGFbR`` is ``Rec + TGFb_pRec``. The **immunoprecipitation** observables (``S23IP_``, ``S2IP_``, ``S3IP_``, ``S4IP_`` plus a
state) are fractions of subunits that the formulas write out species by species; here they are generated from the subunits each species is made of: the pool is the
species that contain the precipitated protein, and the numerator counts the subunits of one state (``S2``, ``pS2``, ``ppS2``, ...) or of one protein (``tS2``) in
that pool, as a percentage of the same protein's subunits (a state) or of the pool's subunits (a protein). Three variants are by experiment: ``molecules_per_cell``
is the count itself, ``ratios`` divides by the S2 and S3 subunits only, and ``complexes_all`` of the combined S2/S3 precipitation gives the complex ``ppS2_ppS3_S4`` a
weight of 4 in the denominator (and 2 in the S4 numerator) where its three subunits would give 3 and 1: PEtab's formulas say so, and it is reproduced
(``QUIRK``). ``tests/test_lucarelli.py`` compares every one of the 65 rules with PEtab's formula at random species values.
"""
import re

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cell"
GENES = "ABCDEFGHIJKL"
# the three trimers PEtab's rate constants let form: (subunits, rate constant). Names are the subunits, in this order.
COMPLEXES = (("ppS2", "ppS3", "ppS3", "k_233"), ("ppS2", "S4", "S4", "k_244"), ("ppS2", "ppS3", "S4", "k_234"))
MONOMERS = ("S2", "pS2", "ppS2", "S3", "pS3", "ppS3", "S4")
# PEtab's gene observables: the gene each of them measures
GENE_OF = {"Ski": "A", "Skil": "B", "Dnmt3a": "C", "Sox4": "D", "Jun": "E", "Smad7": "F", "Klf10": "G", "Bmp4": "H", "Cxcl15": "I", "Dusp5": "J", "Tgfa": "K",
           "Pdk4": "L"}
# PEtab's weights that are not the number of subunits (combined S2/S3 precipitation, "complexes_all"): the complex ppS2_ppS3_S4 counts 4 in the pool and 2 S4
QUIRK_POOL, QUIRK_S4 = {"ppS2_ppS3_S4": 4}, {"ppS2_ppS3_S4": 2}

OBSERVABLE_IDS = (
    "Bmp4_gene_expression_OE_nExpID100", "Cxcl15_gene_expression_OE_nExpID100", "Dnmt3a_gene_expression_OE_nExpID100",
    "Dusp5_gene_expression_OE_nExpID100", "Jun_gene_expression_OE_nExpID100", "Klf10_gene_expression_OE_nExpID100",
    "Pdk4_gene_expression_OE_nExpID100", "S23IP_S2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_S3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_pS2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_pS3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_ppS2_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_ppS3_MSPL2_PL_hepa16_pS2_pS3_time_course_nExpID5",
    "S23IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1",
    "S23IP_tS2_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10", "S23IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S23IP_tS3_MSPL2_PL_PN_molecules_per_cell_hepa16_ratios_nExpID10", "S23IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S23IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S2IP_S2_MSPL2_complexes_all_hepa16_time_course_nExpID6", "S2IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S2IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_pS2_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S2IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S2IP_ppS2_MSPL2_complexes_all_hepa16_time_course_nExpID6", "S2IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S2IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S2IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S2IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S2IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S3IP_S2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_S3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S3IP_pS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_pS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S3IP_ppS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_ppS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S3IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S3IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S3IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S3IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S4IP_tS2_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S4IP_tS2_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S4IP_tS3_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2", "S4IP_tS3_MSPL2_complexes_all_hepa16_time_course_nExpID6",
    "S4IP_tS4_MSPL2_PL_PN_molecules_per_cell_hepa16_nExpID1", "S4IP_tS4_MSPL2_complexes_all_hepa16_no_single_complex_nExpID2",
    "S4IP_tS4_MSPL2_complexes_all_hepa16_time_course_nExpID6", "Ski_gene_expression_OE_nExpID100", "Skil_gene_expression_OE_nExpID100",
    "Smad7_gene_expression_OE_nExpID100", "Sox4_gene_expression_OE_nExpID100", "TGFbR_PL_PN_TGFbR_hepa16_nExpID11",
    "Tgfa_gene_expression_OE_nExpID100",
)


def sp(name):
    return f"{name}_{COMP}"


def conc(name):
    return f"({sp(name)} / V_{COMP})"


def complex_name(subunits):
    return "_".join(subunits)


def members(species):
    """The subunits a species is made of."""
    return species.split("_") if species in [complex_name(c[:3]) for c in COMPLEXES] else [species]


def protein(subunit):
    """``ppS2`` -> ``S2``."""
    return subunit.lstrip("p")


SMAD_SPECIES = MONOMERS + tuple(complex_name(c[:3]) for c in COMPLEXES)


class TgfbSmad_Lucarelli_CellSystems2018(PyAntiGenModule):
    """The 40 reactions: receptor, SMAD phosphorylation, the three complexes, and twelve genes. A species in a rate law is its concentration (the engine divides
    by the volume), so the rates are written as PEtab writes them."""

    def build(self):
        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{sp(s)}]" for s in reactants), " + ".join(f"[{sp(s)}]" for s in products), "custom", rate)

        V = f"V_{COMP}"
        rxn("receptor_activation", ["TGFb", "Rec"], ["TGFb_pRec"], f"{V} * Rec_act * {sp('Rec')} * {sp('TGFb')}")
        rxn("receptor_degradation", ["TGFb_pRec"], [], f"{V} * pRec_degind * {sp('TGFb_pRec')}")
        for n in ("2", "3"):                                                       # the receptor phosphorylates SMAD2 and SMAD3; two dephosphorylation steps
            rxn(f"S{n}_phosphorylation", [f"S{n}"], [f"ppS{n}"], f"{V} * S_phos * {sp('S' + n)} * {sp('TGFb_pRec')}")
            rxn(f"ppS{n}_dephosphorylation", [f"ppS{n}"], [f"pS{n}"], f"{V} * S_dephosphos * {sp('ppS' + n)}")
            rxn(f"pS{n}_dephosphorylation", [f"pS{n}"], [f"S{n}"], f"{V} * S_dephos * {sp('pS' + n)}")
        for *subunits, k in COMPLEXES:
            cx = complex_name(subunits)
            order = " * ".join(f"{sp(s)}" + (f"^{subunits.count(s)}" if subunits.count(s) > 1 else "") for s in dict.fromkeys(subunits))
            rxn(f"{cx}_formation", subunits, [cx], f"{V} * {k} * {order}")
            for phospho in dict.fromkeys(s for s in subunits if s.startswith("pp")):      # each phosphorylated kind loses its phosphate and the complex falls apart
                rest = list(subunits)
                rest.remove(phospho)
                released = [phospho.replace("pp", "p", 1)] + rest
                rxn(f"{cx}_dephosphorylation_of_{phospho}", [cx], released, f"{V} * {subunits.count(phospho)} * S_dephosphos * {sp(cx)}")
        for g in GENES:
            gene = f"gene{g}"
            production = (f"({gene}_turn + {gene}_act2 * {sp('ppS2_S4_S4')} + {gene}_act1 * {sp('ppS2_ppS3_S4')} + {gene}_act3 * {sp('ppS2_ppS3_ppS3')}) / "
                          f"({gene}_inh2 * {sp('ppS2_S4_S4')} + {gene}_inh1 * {sp('ppS2_ppS3_S4')} + {gene}_inh3 * {sp('ppS2_ppS3_ppS3')} + 1)")
            rxn(f"{gene}_production", [], [gene], f"{V} * ({production})")
            rxn(f"{gene}_turnover", [gene], [], f"{V} * {gene}_turn * {sp(gene)}")


def _sum(weights):
    terms = [f"{c} * {conc(s)}" if c != 1 else conc(s) for s, c in weights.items() if c]
    return " + ".join(terms) if terms else "0"


def immunoprecipitation(observable_id):
    """The rule of one ``S23IP_`` / ``S2IP_`` / ``S3IP_`` / ``S4IP_`` observable, from the subunits of the species (see the module's description)."""
    name, assay = observable_id.split("_MSPL2")[0], observable_id
    antibody, state = name.split("_", 1)
    precipitated = {"S23IP": {"S2", "S3"}, "S2IP": {"S2"}, "S3IP": {"S3"}, "S4IP": {"S4"}}[antibody]
    pool = [s for s in SMAD_SPECIES if any(protein(m) in precipitated for m in members(s))]
    quirk = antibody == "S23IP" and "complexes_all" in assay and state.startswith("t")

    def numerator(count):
        return {s: count(s) for s in pool}

    if state.startswith("t"):                                                   # the subunits of one protein, in the whole pool
        wanted = state[1:]
        num = numerator(lambda s: sum(1 for m in members(s) if protein(m) == wanted))
        if quirk and wanted == "S4":
            num.update({s: c for s, c in QUIRK_S4.items() if s in num})
        if antibody == "S23IP" and "ratios" in assay:
            den = {s: sum(1 for m in members(s) if protein(m) in precipitated) for s in pool}
        else:
            den = {s: (QUIRK_POOL.get(s, len(members(s))) if quirk else len(members(s))) for s in pool}
    else:                                                                       # the subunits in one state, among those of that protein
        num = numerator(lambda s: sum(1 for m in members(s) if m == state))
        den = {s: sum(1 for m in members(s) if protein(m) == protein(state)) for s in pool}
    if "molecules_per_cell" in assay and "ratios" not in assay:                  # the count itself
        return _sum(num)
    return f"100 * ({_sum(num)}) / ({_sum(den)})" if any(num.values()) else "0"


class Observables_Lucarelli_CellSystems2018(PyAntiGenModule):
    """PEtab's 65 observables as rules (the SMAD species are amounts, so each divides by the volume)."""

    def build(self):
        for oid in OBSERVABLE_IDS:
            if oid.endswith("_gene_expression_OE_nExpID100"):
                self.add_rule(f"{oid} := log10({conc('gene' + GENE_OF[oid.split('_')[0]])} + gene_offset)")
            elif oid.startswith("TGFbR_"):
                self.add_rule(f"{oid} := {conc('Rec')} + {conc('TGFb_pRec')}")
            else:
                self.add_rule(f"{oid} := {immunoprecipitation(oid)}")
