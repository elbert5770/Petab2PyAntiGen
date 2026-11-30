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


# What PEtab estimates (parameters.tsv): six parameters on log10 scales, the basic reproduction number R0 (1.5 to 5), the recovery rate gamma (0.01 to 0.2) and the initially infected I0 (100 to 1,000 in
# California, 1,000 to 10,000 in New York) of each state, and the two standard deviations sd_I_CA and sd_I_NY, which the engine profiles out. R0_NY starts on its lower bound.
BOUNDS = {
    "R0_NY": (1.5, 5.0),
    "gamma_NY": (0.01, 0.2),
    "I0_NY": (1e3, 1e4),
    "R0_CA": (1.5, 5.0),
    "gamma_CA": (0.01, 0.2),
    "I0_CA": (1e2, 1e3),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Bertozzi_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's six parameters (and two profiled standard deviations) to the 22 daily counts of the two states."""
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
        groups={"Bertozzi": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Bertozzi_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Bertozzi = _build_Bertozzi_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. share_models: the two states compile to one AMICI model. No Levenberg-Marquardt: it needs every sigma
# declared, and PEtab estimates two.
GRADIENT = {"rtol": 1e-8, "atol": 1e-8, "retry": [[1e-6, 1e-6], [1e-5, 1e-5], [1e-4, 1e-4]], "share_models": True}
OPTIMIZATION_Bertozzi_amici = _build_Bertozzi_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
