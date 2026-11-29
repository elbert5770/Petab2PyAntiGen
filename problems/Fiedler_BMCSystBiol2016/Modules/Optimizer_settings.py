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


# What PEtab estimates (parameters.tsv): 22 parameters, all on a log10 scale: the kinetic constants of the cascade and the clock of k1max, the eight gels' scales and the two sigmas. The three totals are fixed at 1.
BOUNDS = {
    "K_1": (1e-05, 1000.0),
    "K_2": (1e-05, 1000.0),
    "K_3": (1e-05, 1000.0),
    "k10": (1e-05, 100000.0),
    "k11": (1e-05, 100000.0),
    "k2": (1e-05, 100000.0),
    "k3": (1e-05, 100000.0),
    "k4": (1e-05, 100000.0),
    "k5": (1e-05, 100000.0),
    "k6": (1e-05, 100000.0),
    "s_pErk_20140430_gel1": (1e-05, 1000.0),
    "s_pErk_20140430_gel2": (1e-05, 1000.0),
    "s_pErk_20140505_gel1": (1e-05, 1000.0),
    "s_pErk_20140505_gel2": (1e-05, 1000.0),
    "s_pMek_20140430_gel1": (1e-05, 1000.0),
    "s_pMek_20140430_gel2": (1e-05, 1000.0),
    "s_pMek_20140505_gel1": (1e-05, 1000.0),
    "s_pMek_20140505_gel2": (1e-05, 1000.0),
    "sigma_pErk": (1e-05, 1000.0),
    "sigma_pMek": (1e-05, 1000.0),
    "tau1": (1e-08, 100000000.0),
    "tau2": (1e-08, 100000000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Fiedler_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's parameters to the 72 measurements of 3 conditions, the sigma of each point a rule of the model."""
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
        groups={"Fiedler": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Fiedler_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Fiedler = _build_Fiedler_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: the sigmas are estimated and depend on the parameters.
# Small states (pRAF is 2e-6 at rest): AMICI's tolerances have to be absolute-small too (see the Giordano_Nature2020 notes in the README); the retry ladder is kept as tight.
GRADIENT = {"rtol": 1e-10, "atol": 1e-14, "retry": [[1e-9, 1e-12], [1e-8, 1e-11]], "share_models": True}
OPTIMIZATION_Fiedler_amici = _build_Fiedler_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
