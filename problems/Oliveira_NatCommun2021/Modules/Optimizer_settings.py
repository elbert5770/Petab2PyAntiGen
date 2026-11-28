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


# What PEtab estimates (parameters.tsv), all on a log10 scale: 12 parameters, 10 of them here (t_2 and beta_2 change nothing, see the module).
BOUNDS = {
    "beta_0": (1e-8, 2.0), "beta_1": (1e-8, 2.0),                       # transmission before and after the first intervention
    "t_1": (9.0, 40.0),                                                    # day of the first intervention
    "delta_": (1e-8, 0.75),                                                # infectiousness of the asymptomatic relative to the symptomatic
    "h_hosp_rate": (0.05, 0.25), "gamma_h": (0.0833333333, 0.25), "gamma_u": (0.0833333333, 0.3333333333),
    "exposed_init_concentration": (1e-12, 1.0), "asymptomatic_init_concentration": (1e-12, 1.0), "symptomatic_init_concentration": (1e-12, 1.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Oliveira_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's estimated parameters to the daily cumulative deaths and cases, sigma 1 on each."""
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
        groups={"Oliveira": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "interior", "loss_config": Oliveira_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Oliveira = _build_Oliveira_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Oliveira_amici = _build_Oliveira_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
# Levenberg-Marquardt on AMICI: the sigma is declared (1), as least squares needs.
OPTIMIZATION_Oliveira_lm = _build_Oliveira_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
