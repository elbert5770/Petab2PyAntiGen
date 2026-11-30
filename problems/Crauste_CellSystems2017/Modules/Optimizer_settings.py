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


# What PEtab estimates (parameters.tsv): 12 parameters, all on a log10 scale: the naive cells' death and the conversion rates between the four cell types, the effectors' proliferation, the
# pathogen's growth and the killing of the pathogen and of the late effectors. Three bounds are 1e-10 (the others 1e-5), and several nominal values sit on a bound.
BOUNDS = {
    "delta_EL": (1e-05, 1000.0),
    "delta_LM": (1e-05, 1000.0),
    "delta_NE": (1e-05, 1000.0),
    "mu_EE": (1e-05, 1000.0),
    "mu_LE": (1e-10, 1000.0),
    "mu_LL": (1e-10, 1000.0),
    "mu_N": (1e-05, 1000.0),
    "mu_P": (1e-05, 1000.0),
    "mu_PE": (1e-10, 1000.0),
    "mu_PL": (1e-05, 1000.0),
    "rho_E": (1e-05, 1000.0),
    "rho_P": (1e-05, 1000.0)
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Crauste_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 12 parameters to the 21 counts of four cell types, a sigma declared on each."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: min(max(nominal[n], BOUNDS[n][0]), BOUNDS[n][1]) for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale="log10",
        groups={"Crauste": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "model1_data1", "loss_config": Crauste_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Crauste = _build_Crauste_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. Tight tolerances: the counts are 1 to 1e5 and the rates stiff when a
# parameter sits at 1e-10 or 1e3 (see the Giordano_Nature2020 notes in the README).
GRADIENT = {"rtol": 1e-10, "atol": 1e-14, "retry": [[1e-9, 1e-12], [1e-8, 1e-11]]}
OPTIMIZATION_Crauste_amici = _build_Crauste_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
# Levenberg-Marquardt on AMICI: every sigma is declared (a number per measurement), as least squares needs.
OPTIMIZATION_Crauste_lm = _build_Crauste_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
