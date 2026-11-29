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


# What PEtab estimates (parameters.tsv): 19 parameters, all on a log10 scale in 1e-8 .. 1e8: the rate constants of the 9 reactions (and the receptor's turnover), the initial amounts of
# EGFR, Akt and S6, and the scale of each of the three observables.
BOUNDS = {
    "EGFR_turnover": (1e-08, 100000000.0),
    "init_AKT": (1e-08, 100000000.0),
    "init_EGFR": (1e-08, 100000000.0),
    "init_S6": (1e-08, 100000000.0),
    "reaction_1_k1": (1e-08, 100000000.0),
    "reaction_1_k2": (1e-08, 100000000.0),
    "reaction_2_k1": (1e-08, 100000000.0),
    "reaction_2_k2": (1e-08, 100000000.0),
    "reaction_3_k1": (1e-08, 100000000.0),
    "reaction_4_k1": (1e-08, 100000000.0),
    "reaction_5_k1": (1e-08, 100000000.0),
    "reaction_5_k2": (1e-08, 100000000.0),
    "reaction_6_k1": (1e-08, 100000000.0),
    "reaction_7_k1": (1e-08, 100000000.0),
    "reaction_8_k1": (1e-08, 100000000.0),
    "reaction_9_k1": (1e-08, 100000000.0),
    "scaling_pAkt_tot": (1e-08, 100000000.0),
    "scaling_pEGFR_tot": (1e-08, 100000000.0),
    "scaling_pS6_tot": (1e-08, 100000000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Fujita_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 19 parameters to the 144 measurements of the six EGF steps, a sigma declared on each."""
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
        groups={"Fujita": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Fujita_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Fujita = _build_Fujita_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Fujita_amici = _build_Fujita_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
# Levenberg-Marquardt on AMICI: every sigma is declared (a number per measurement), as least squares needs.
OPTIMIZATION_Fujita_lm = _build_Fujita_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
