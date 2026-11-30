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


# What PEtab estimates (parameters.tsv): 18 parameters on log10 scales (and four noise parameters, which the engine profiles out): the fourteen rate constants of the receptor, IRS1 and feedback
# (1e-6 to 5e5; k1d, k1e and k1f sit on a bound at PEtab's optimum) and the four scales of the observables (10 to 2e5).
BOUNDS = {
    "k1a": (1e-06, 500000.000000001),
    "k1aBasic": (1e-06, 500000.000000001),
    "k1b": (1e-06, 500000.000000001),
    "k1c": (1e-06, 500000.000000001),
    "k1d": (1e-06, 500000.000000001),
    "k1e": (1e-06, 500000.000000001),
    "k1f": (1e-06, 500000.000000001),
    "k1g": (1e-06, 500000.000000001),
    "k1r": (1e-06, 500000.000000001),
    "k21": (1e-06, 500000.000000001),
    "k22": (1e-06, 500000.000000001),
    "k3": (1e-06, 500000.000000001),
    "k_IRP_1Step": (10.0, 200000.0),
    "k_IRSiP_1Step": (10.0, 200000.0),
    "k_IRSiP_2Step": (10.0, 200000.0),
    "k_IRSiP_DosR": (10.0, 200000.0),
    "km2": (1e-06, 500000.000000001),
    "km3": (1e-06, 500000.000000001),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Brannmark_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 18 parameters (and four profiled sigmas) to the 43 measurements of eight conditions."""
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
        groups={"Brannmark": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Brannmark_loss_config, "weight": 1.0, "sigma_block": "Brannmark"}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Brannmark = _build_Brannmark_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. share_models: the eight conditions compile to a few AMICI models (which inputs an event sets).
# No Levenberg-Marquardt: it needs every sigma declared, and PEtab estimates four.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True}
OPTIMIZATION_Brannmark_amici = _build_Brannmark_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
