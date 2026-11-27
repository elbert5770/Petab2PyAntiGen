"""EGFR dimerization, multisite phosphorylation and adaptor binding (Salazar-Cavazos et al., Mol Biol Cell 2020).

PEtab's SBML is the output of a rule-based model: 618 reactions among 75 species that are named ``species_1`` ... ``species_75``. They are
18 modification states of one receptor in four forms, and three free species:

    state   Y1068 (u unphosphorylated, p phosphorylated, g phosphorylated and GRB2-bound)
            Y1173 (u, p, s phosphorylated and SHC1-bound)
            YN    (u, p)            the other tyrosines taken together                  3 x 3 x 2 = 18 states
    form    Free      receptor without EGF
            Bound     receptor with EGF, not in a dimer
            Donor     receptor with EGF in a dimer, the one that phosphorylates at the full rate
            Receiver  receptor with EGF in a dimer, phosphorylated at ``ratio_kphos_receiver`` times that rate       4 x 18 = 72 species
    and     EGF, GRB2, SHC1 (free)                                                                                     75 species

and the reactions are eight patterns over them (the counts are PEtab's, which this reproduces reaction for reaction):

    EGF + Free_s  <->  Bound_s                           ligand binding                                      18 + 18
    Bound_s + Bound_t -> Donor_s + Receiver_t            dimerization, ordered pairs of states (kp_dim/2)      324
    Donor_s, Receiver_s -> Bound_s                       the dimer dissociates                                 36
    Donor_s, Receiver_s: u -> p at Y1068, Y1173, YN      phosphorylation in a dimer                            42
    every form: p -> u at Y1068, Y1173, YN               dephosphorylation (not of a site that holds an adaptor) 84
    every form: GRB2 + (Y1068 p) <-> (Y1068 g), SHC1 + (Y1173 p) <-> (Y1173 s)                                  96

The receptor is a monomer in each species: a dimer is a Donor and a Receiver that arise together, and each dissociates by itself. All amounts are
molecules in a compartment of size 1. EGF is set by each experiment (data/SalazarCavazos_MBoC2020_conditions.csv, ``EGFconc`` in M, times
Avogadro's number and the medium volume); the GRB2 and SHC1 totals are fitted parameters and the initial amounts of the free adaptors.
"""
import itertools

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "C1"
FORMS = ("Free", "Bound", "Donor", "Receiver")
DIMER = ("Donor", "Receiver")
STATES = list(itertools.product("upg", "ups", "up"))          # (Y1068, Y1173, YN)


def R(form, state):
    """Name of the receptor species in ``form`` with modification ``state``, e.g. ``EGFR_Donor_pup_C1``."""
    return f"EGFR_{form}_{''.join(state)}_{COMP}"


def sp(name):
    return f"{name}_{COMP}"


class EgfrSignaling_SalazarCavazos_MBoC2020(PyAntiGenModule):
    """The 618 reactions."""

    def build(self):
        EGF, GRB2, SHC1 = sp("EGF"), sp("GRB2"), sp("SHC1")

        def rxn(name, reactants, products, rate):
            self.add_reaction(name, " + ".join(f"[{s}]" for s in reactants), " + ".join(f"[{s}]" for s in products), "MA", rate)

        def tag(state):
            return "".join(state)

        for s in STATES:
            # ligand binding and release
            rxn(f"EGF_binding_{tag(s)}", [EGF, R("Free", s)], [R("Bound", s)], "kp_EGF")
            rxn(f"EGF_release_{tag(s)}", [R("Bound", s)], [EGF, R("Free", s)], "km_EGF")
            # the dimer dissociates
            for form in DIMER:
                rxn(f"Dimer_dissociation_{form}_{tag(s)}", [R(form, s)], [R("Bound", s)], "km_dim_L_L")
            # dimerization: ordered pairs, the first becomes the donor and the second the receiver
            for t in STATES:
                rxn(f"Dimerization_{tag(s)}_{tag(t)}", [R("Bound", s), R("Bound", t)], [R("Donor", s), R("Receiver", t)], "_rateLaw1")

        for form in FORMS:
            for s in STATES:
                y68, y73, yn = s
                # dephosphorylation: only a site that holds no adaptor
                if y68 == "p":
                    rxn(f"Y1068_dephosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, ("u", y73, yn))], "kdephosY1068__FREE * kdephosY1068_f")
                if y73 == "p":
                    rxn(f"Y1173_dephosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, (y68, "u", yn))],
                        "kdephosY1068__FREE * kdephosY1173_f * ratio_kdephosY1173")
                if yn == "p":
                    rxn(f"YN_dephosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, (y68, y73, "u"))], "kdephosYN__FREE")
                # adaptor binding and release
                if y68 == "p":
                    rxn(f"GRB2_binding_{form}_{tag(s)}", [GRB2, R(form, s)], [R(form, ("g", y73, yn))], "kp_GE")
                if y68 == "g":
                    rxn(f"GRB2_release_{form}_{tag(s)}", [R(form, s)], [GRB2, R(form, ("p", y73, yn))], "km_GE")
                if y73 == "p":
                    rxn(f"SHC1_binding_{form}_{tag(s)}", [SHC1, R(form, s)], [R(form, (y68, "s", yn))], "kp_SE")
                if y73 == "s":
                    rxn(f"SHC1_release_{form}_{tag(s)}", [R(form, s)], [SHC1, R(form, (y68, "p", yn))], "km_SE")

        # phosphorylation in a dimer; the receiver is slower by ratio_kphos_receiver
        for form, slower in (("Donor", ""), ("Receiver", " * ratio_kphos_receiver")):
            for s in STATES:
                y68, y73, yn = s
                if y68 == "u":
                    rxn(f"Y1068_phosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, ("p", y73, yn))],
                        f"kdephosY1068__FREE * kphos_f{slower} * ratio_kpkd_Y1068__FREE")
                if y73 == "u":
                    rxn(f"Y1173_phosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, (y68, "p", yn))],
                        f"kdephosY1068__FREE * kphos_f * ratio_kphosY1173{slower} * ratio_kpkd_Y1068__FREE")
                if yn == "u":
                    rxn(f"YN_phosphorylation_{form}_{tag(s)}", [R(form, s)], [R(form, (y68, y73, "p"))],
                        f"kdephosYN__FREE * kphos_f{slower} * ratio_kpkd_YN__FREE")


def _sum(species):
    return " + ".join(species)


class Observables_SalazarCavazos_MBoC2020(PyAntiGenModule):
    """PEtab's observables: percentages of the receptor that is phosphorylated at Y1068, at Y1173, or anywhere."""

    def build(self):
        every = [R(f, s) for f in FORMS for s in STATES]
        self.add_rule(f"EGFRtot := {_sum(every)}")
        self.add_rule(f"pY1068 := {_sum(R(f, s) for f in FORMS for s in STATES if s[0] in 'pg')}")
        self.add_rule(f"pY1173 := {_sum(R(f, s) for f in FORMS for s in STATES if s[1] in 'ps')}")
        self.add_rule(f"unphosR := {_sum(R(f, ('u', 'u', 'u')) for f in FORMS)}")
        self.add_rule("observable_pY1068_percent := 100 * pY1068 / EGFRtot")
        self.add_rule("observable_pY1173_percent := 100 * pY1173 / EGFRtot")
        self.add_rule("observable_phosR_per := 100 * (EGFRtot - unphosR) / EGFRtot")
