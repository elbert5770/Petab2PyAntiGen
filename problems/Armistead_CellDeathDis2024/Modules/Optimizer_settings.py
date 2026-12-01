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


# What PEtab estimates (parameters.tsv): the eight rate constants and the four noise proportions on log10 scales, and the two feedback strengths alpha_hai1a and alpha_cer on linear ones. The
# published values sit on or next to the bounds of several of them (k0, k2 at 1000; k3, k5 at 0.001; alpha_hai1a at 0.5).
BOUNDS = {
    "k00": (0.001, 1000.0),
    "k0": (0.001, 1000.0),
    "k_d": (0.001, 1000.0),
    "k1": (0.001, 1000.0),
    "k2": (0.001, 1000.0),
    "k3": (0.001, 1000.0),
    "k4": (0.001, 1000.0),
    "k5": (0.001, 1000.0),
    "alpha_hai1a": (0.5, 0.999),
    "alpha_cer": (-0.999, -0.001),
    "sd_Sphinga_obs": (0.001, 1000.0),
    "sd_Cer_obs": (0.001, 1000.0),
    "sd_Sphingo_obs": (0.001, 1000.0),
    "sd_S1P_obs": (0.001, 1000.0),
}
LINEAR = ['alpha_hai1a', 'alpha_cer']


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Armistead_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 14 parameters to the 58 measurements of 2 conditions."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: min(max(nominal[n], BOUNDS[n][0]), BOUNDS[n][1]) for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale={n: "lin" if n in LINEAR else "log10" for n in names},
        groups={"Armistead": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Armistead_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Armistead = _build_Armistead_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. share_models: the two conditions compile to one AMICI model. No Levenberg-Marquardt: the noise depends
# on the signal and is fitted (the loss is not a sum of squares).
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True}
OPTIMIZATION_Armistead_amici = _build_Armistead_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
