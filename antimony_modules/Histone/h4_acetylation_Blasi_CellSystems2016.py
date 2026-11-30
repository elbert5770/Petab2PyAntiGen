"""Acetylation of the four lysines of histone H4 (K5, K8, K12, K16) as a network of 16 states (Blasi et al., Cell Systems 2016; PEtab id Blasi_CellSystems2016).

A state is the set of acetylated lysines (``0ac`` none, ``k5``, ``k8k16``, ... ``4ac`` all four); ``x_<state>`` is its fraction of H4, the fractions sum to 1 and start at ``x_0ac = 1``. Each of the 32
edges adds one lysine to a state (a state with ``n`` lysines has ``4 - n`` of them) and is a reversible first-order step in one net rate,

    x_<from> -> x_<to>      V * (a_<from>_<to> * x_<from> - d * x_<to>)

with the acetylation rate ``a`` of the edge and one deacetylation rate ``d`` (fixed at 1 in PEtab). Seven edges have a rate of their own (``SPECIAL``); every other acetylation rate is ``a_basal``
(the SBML's 25 assignment rules ``a_k5 := a_basal`` ...). Edges are named after the SBML's: ``a_<from>_<to>`` with the lysine that is added written out of the product's name when the edge is the
acetylation of one site on a ``from`` state (``a_k5_k5k12`` is ``k5`` -> ``k5k12``; ``a_k8`` is ``0ac`` -> ``k8``; ``a_k8k12k16_4ac`` is ``k8k12k16`` -> ``4ac``).

PEtab measures the fraction of each state at a steady state (``time = inf``) with log-normal noise and one sigma for all: the observables are ``log`` rules (the data file holds the log of the
measurements). Fifteen states are measured (``k5k16`` is not).
"""
from itertools import combinations

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Default"
LYSINES = ("k5", "k8", "k12", "k16")                      # in the order the SBML writes a state's name
SPECIAL = {                                                 # (from, to): the edge's own acetylation rate; every other edge is a_basal
    ("0ac", "k8"): "a_k8",
    ("k5", "k5k12"): "a_k5_k5k12",
    ("k12", "k5k12"): "a_k12_k5k12",
    ("k16", "k12k16"): "a_k16_k12k16",
    ("k5k12", "k5k8k12"): "a_k5k12_k5k8k12",
    ("k12k16", "k8k12k16"): "a_k12k16_k8k12k16",
    ("k8k12k16", "4ac"): "a_k8k12k16_4ac",
}
MEASURED = ("0ac", "4ac", "k12", "k12k16", "k16", "k5", "k5k12", "k5k12k16", "k5k8", "k5k8k12", "k5k8k16", "k8", "k8k12", "k8k12k16", "k8k16")


def states():
    """The 16 states, from the empty one to the full one: the sets of acetylated lysines, named in the order of LYSINES."""
    out = []
    for n in range(5):
        for combo in combinations(range(4), n):
            out.append("".join(LYSINES[i] for i in combo) if 0 < n < 4 else ("0ac" if n == 0 else "4ac"))
    return out


def lysines_of(state):
    return set() if state == "0ac" else set(LYSINES) if state == "4ac" else {k for k in LYSINES if k in state}


def edges():
    """The 32 edges (from, to) in the SBML's order: by the size of the source state, then the source, then the lysine added (the order of the target's name)."""
    names = {frozenset(lysines_of(s)): s for s in states()}
    out = []
    for s in states():
        have = lysines_of(s)
        for k in LYSINES:
            if k not in have:
                out.append((s, names[frozenset(have | {k})]))
    return out


def rate_name(edge):
    return SPECIAL.get(edge, "a_basal")


def observable_ids():
    return [f"observable_{s}" for s in MEASURED]


class H4Acetylation_Blasi_CellSystems2016(PyAntiGenModule):
    """The 32 edges of the SBML as net reactions."""

    def build(self):
        S = lambda state: f"x_{state}_{COMP}"                                          # noqa: E731
        for src, dst in edges():
            self.add_reaction(f"acetylate_{src}_to_{dst}", [S(src)], [S(dst)], "custom", f"V_{COMP} * ({rate_name((src, dst))} * {S(src)} - d * {S(dst)})")


class Observables_Blasi_CellSystems2016(PyAntiGenModule):
    """PEtab's fifteen observables: the natural log of the fraction of a state."""

    def build(self):
        for state in MEASURED:
            self.add_rule(f"observable_{state} := log(x_{state}_{COMP})")
