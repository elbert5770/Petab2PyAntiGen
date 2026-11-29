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


# What PEtab estimates (parameters.tsv), all on a log10 scale: six rate constants of the model, the two offsets of the observables, and the five standard
# deviations of the noise (a sigma is a parameter of the model here: the rules noise_<observable> read it, and the loss reads those).
BOUNDS = {
    "k_imp": (1e-10, 10000000000.0),
    "k_syn_R_M": (1e-10, 10000000000.0),
    "k_syn_R_C": (1e-10, 10000000000.0),
    "k_syn_R_V": (1e-10, 10000000000.0),
    "k_bind_M1": (1e-10, 10000000000.0),
    "k_rel": (1e-10, 10000000000.0),
    "vRNA_offset": (1e-10, 10000000000.0),
    "Int_nuc_off": (1e-10, 10000000000.0),
    "scale_sigma_FracNucInt": (0.001, 1000.0),
    "sigma_RM5": (0.001, 1000.0),
    "sigma_RV": (0.001, 1000.0),
    "sigma_RC": (0.001, 1000.0),
    "sigma_Vrel": (0.001, 1000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Laske_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 13 parameters (the noise ones included) to the 42 measurements of three conditions."""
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
        groups={"Laske": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Laske_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Laske = _build_Laske_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient (through the noise too). No Levenberg-Marquardt: the sigmas are
# fitted, so the loss is not a sum of squares.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True, "prune_sensitivities": True}
OPTIMIZATION_Laske_amici = _build_Laske_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
