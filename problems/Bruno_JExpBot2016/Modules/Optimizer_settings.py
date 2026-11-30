import os
from dataclasses import dataclass, field

import pandas as pd

from .Data import load_conditions
from .Loss_config import *
from AntiGen_paths import MODEL_NAME, REPO_ROOT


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


# What PEtab estimates (parameters.tsv): 13 parameters, all on a log10 scale in 1e-5 .. 1e3: the initial amount of the substrate fed in each condition (six: init_bcar1 and init_bcar2 are the
# two conditions that feed beta-carotene), the five rate constants and szea, the factor by which the enzyme activities of the third and sixth conditions differ (a multiplier of six rates).
BOUNDS = {
    "init_b10_1": (1e-05, 1000.0),
    "init_bcar1": (1e-05, 1000.0),
    "init_bcar2": (1e-05, 1000.0),
    "init_bcry_1": (1e-05, 1000.0),
    "init_ohb10_1": (1e-05, 1000.0),
    "init_zea_1": (1e-05, 1000.0),
    "k5": (1e-05, 1000.0),
    "kb1": (1e-05, 1000.0),
    "kb2": (1e-05, 1000.0),
    "kc1": (1e-05, 1000.0),
    "kc2": (1e-05, 1000.0),
    "kc4": (1e-05, 1000.0),
    "szea": (1e-05, 1000.0)
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Bruno_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 13 parameters to the 77 measurements of six conditions, a sigma declared on each."""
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
        groups={"Bruno": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Bruno_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Bruno = _build_Bruno_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True}
OPTIMIZATION_Bruno_amici = _build_Bruno_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
# Levenberg-Marquardt on AMICI: every sigma is declared (a number per measurement), as least squares needs.
OPTIMIZATION_Bruno_lm = _build_Bruno_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
