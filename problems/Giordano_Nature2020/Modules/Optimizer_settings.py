import os
from dataclasses import dataclass, field

import pandas as pd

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


# What PEtab estimates (parameters.tsv), all on a log10 scale, 1e-3 .. 10: the 43 rate constants of the model and the seven noise parameters (profiled out).
BOUNDS = {
    "alpha_0": (0.001, 10.0),
    "beta_0": (0.001, 10.0),
    "delta_0": (0.001, 10.0),
    "epsilon_0": (0.001, 10.0),
    "eta_0": (0.001, 10.0),
    "gamma_0": (0.001, 10.0),
    "kappa_0": (0.001, 10.0),
    "lam_0": (0.001, 10.0),
    "mu_0": (0.001, 10.0),
    "nu_0": (0.001, 10.0),
    "rho_0": (0.001, 10.0),
    "sigma_0": (0.001, 10.0),
    "tau": (0.001, 10.0),
    "theta": (0.001, 10.0),
    "xi_0": (0.001, 10.0),
    "zeta_0": (0.001, 10.0),
    "alpha_4": (0.001, 10.0),
    "alpha_22": (0.001, 10.0),
    "alpha_28": (0.001, 10.0),
    "beta_4": (0.001, 10.0),
    "beta_22": (0.001, 10.0),
    "delta_4": (0.001, 10.0),
    "delta_22": (0.001, 10.0),
    "epsilon_12": (0.001, 10.0),
    "epsilon_38": (0.001, 10.0),
    "eta_22": (0.001, 10.0),
    "eta_38": (0.001, 10.0),
    "gamma_4": (0.001, 10.0),
    "gamma_22": (0.001, 10.0),
    "gamma_28": (0.001, 10.0),
    "kappa_22": (0.001, 10.0),
    "kappa_38": (0.001, 10.0),
    "lam_22": (0.001, 10.0),
    "mu_22": (0.001, 10.0),
    "nu_22": (0.001, 10.0),
    "rho_22": (0.001, 10.0),
    "rho_38": (0.001, 10.0),
    "sigma_22": (0.001, 10.0),
    "sigma_38": (0.001, 10.0),
    "xi_22": (0.001, 10.0),
    "xi_38": (0.001, 10.0),
    "zeta_22": (0.001, 10.0),
    "zeta_38": (0.001, 10.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Giordano_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 43 parameters (and seven profiled sigmas) to the daily counts of the first 45 days."""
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
        groups={"Giordano": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "pred1", "loss_config": Giordano_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Giordano = _build_Giordano_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: the sigmas are estimated.
# The states are fractions of the population, 1e-6 and below: AMICI's tolerances have to be absolute-small too (atol 1e-10 gave a gradient of the wrong sign at a fitted point;
# the retry ladder is kept as tight).
GRADIENT = {"rtol": 1e-10, "atol": 1e-14, "retry": [[1e-9, 1e-12], [1e-8, 1e-11]]}
OPTIMIZATION_Giordano_amici = _build_Giordano_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
