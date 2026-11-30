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


# What PEtab estimates (parameters.tsv): six rate constants on log10 scales in 1e-5 .. 1e5 (the receptor signal's decay, the import and export of the dimers, the phosphorylation), and the three
# noise parameters, which the engine profiles out. `ratio` and `specC17` are fixed in PEtab (estimate = 0) and are in the parameters file.
BOUNDS = {
    "Epo_degradation_BaF3": (1e-05, 100000.0),
    "k_exp_hetero": (1e-05, 100000.0),
    "k_exp_homo": (1e-05, 100000.0),
    "k_imp_hetero": (1e-05, 100000.0),
    "k_imp_homo": (1e-05, 100000.0),
    "k_phos": (1e-05, 100000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Boehm_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's six parameters (and three profiled sigmas) to the 48 measurements of phosphorylated STAT5."""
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
        groups={"Boehm": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "model1_data1", "loss_config": Boehm_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Boehm = _build_Boehm_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: it needs every sigma declared, and PEtab estimates three.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Boehm_amici = _build_Boehm_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
