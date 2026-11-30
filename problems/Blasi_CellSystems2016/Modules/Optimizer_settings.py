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


# What PEtab estimates (parameters.tsv): eight acetylation rates on log10 scales in 1e-12 .. 1e3 (the basal rate that every edge without a rate of its own shares, and seven edges with one), and
# the noise parameter sigma, which the engine profiles out. The deacetylation rate d is fixed at 1 in PEtab (estimate = 0) and is in the parameters file.
BOUNDS = {
    "a_basal": (1e-12, 1000.0),
    "a_k8": (1e-12, 1000.0),
    "a_k5_k5k12": (1e-12, 1000.0),
    "a_k12_k5k12": (1e-12, 1000.0),
    "a_k16_k12k16": (1e-12, 1000.0),
    "a_k5k12_k5k8k12": (1e-12, 1000.0),
    "a_k12k16_k8k12k16": (1e-12, 1000.0),
    "a_k8k12k16_4ac": (1e-12, 1000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Blasi_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's eight parameters (and one profiled sigma) to the 252 steady-state measurements."""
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
        groups={"Blasi": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "control", "loss_config": Blasi_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Blasi = _build_Blasi_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: it needs every sigma declared, and PEtab estimates one.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Blasi_amici = _build_Blasi_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
