import os
from dataclasses import dataclass, field

import pandas as pd

from .Data import load_conditions
from .Loss_config import *
from AntiGen_paths import MODEL_NAME, REPO_ROOT
from antimony_modules.Signaling.pan_cancer_Froehlich_CellSystems2018 import CELL_LINES, DENOMINATOR, NUMERATOR, REACTIONS, parse


@dataclass
class Optimization:
    param_names: list
    x0: list
    bounds: list = None
    method: str = "Nelder-Mead"
    optimizer_kwargs: dict = field(default_factory=dict)
    group_normalization: str = "mean_over_groups"  # "mean_over_groups" | "sum_over_groups"
    groups: dict = field(default_factory=dict)       # nested group/loss configuration
    passive_simulations: list = field(default_factory=list) # passive simulations to run for plotting
    # None/"lin" keeps a parameter linear; "log10" fits log10(p). A string applies to all, a dict names them.
    # x0 and bounds stay in linear units; so does everything reported back.
    parameter_scale: object = None


def estimated_names():
    """What PEtab estimates (4,231 parameters, all on a log10 scale between 0.01 and 100): the rate constants the reactions have (``r<N>_k0`` and ``r<N>_kd`` where the kind says so, one
    ``r<N>_kE<i>`` per modifier), the 16 weights of the observable and the 143 cell lines' scales. The gene's synthesis, drug-target and translocation constants are not estimated: the SBML
    has them and the conditions set them."""
    names = []
    for line in REACTIONS.strip().splitlines():
        num, kind, _, _, modifiers = parse(line)
        if kind in ("S", "T", "L"):
            continue
        if "k" in kind:
            names.append(f"r{num}_k0")
        if "d" in kind:
            names.append(f"r{num}_kd")
        if "E" in kind:
            names += [f"r{num}_kE{i + 1}" for i in range(len(modifiers))]
    return names + [f"weight_proliferation_SP_{s}" for s in NUMERATOR + DENOMINATOR] + [f"scaling_proliferation_{line}" for line in CELL_LINES]


BOUNDS = {name: (0.01, 100.0) for name in estimated_names()}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Froehlich_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """PEtab's 4,231 parameters against the 9,169 steady-state measurements, sigma 1 on each."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: nominal[n] for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale="log10",
        groups={"Froehlich": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Froehlich_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Froehlich = _build_Froehlich_fit()

# The same on AMICI (analytic_gradient). NOT RUN for this problem: one objective evaluation is 9,169 steady states and one gradient (4,231 parameters) about 2 s each: see README.
GRADIENT = {"rtol": 1e-8, "atol": 1e-12, "retry": [[1e-6, 1e-10], [1e-5, 1e-9]], "share_models": True}
OPTIMIZATION_Froehlich_amici = _build_Froehlich_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
