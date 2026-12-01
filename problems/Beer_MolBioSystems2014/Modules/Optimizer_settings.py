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


# What PEtab estimates (parameters.tsv): 70 parameters on log10 scales, and the two standard deviations sd_Bacnorm and sd_IndconcNormRange, which the engine profiles out. Per experiment (19): the culture's
# carrying capacity Bacmax, its growth rate beta and the lag time tau; per strain (4: wt, T1, T3, T5): the glucose uptake ksyn, the dimerisation kdim and the degradation kdegi of the reporter; and the
# initial culture init_Bac. All in 1e-5 .. 1e5 (init_Bac from 1e-20).
BOUNDS = {
    "Bacmax_typeIDT1_ExpID1": (1e-05, 100000.0),
    "Bacmax_typeIDT1_ExpID2": (1e-05, 100000.0),
    "Bacmax_typeIDT1_ExpID3": (1e-05, 100000.0),
    "Bacmax_typeIDT1_ExpID4": (1e-05, 100000.0),
    "Bacmax_typeIDT1_ExpID5": (1e-05, 100000.0),
    "Bacmax_typeIDT1_ExpID6": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID1": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID2": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID3": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID4": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID5": (1e-05, 100000.0),
    "Bacmax_typeIDT3_ExpID6": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID1": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID2": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID3": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID4": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID5": (1e-05, 100000.0),
    "Bacmax_typeIDT5_ExpID6": (1e-05, 100000.0),
    "Bacmax_typeIDwt_ExpID4": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID1": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID2": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID3": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID4": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID5": (1e-05, 100000.0),
    "beta_typeIDT1_ExpID6": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID1": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID2": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID3": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID4": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID5": (1e-05, 100000.0),
    "beta_typeIDT3_ExpID6": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID1": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID2": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID3": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID4": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID5": (1e-05, 100000.0),
    "beta_typeIDT5_ExpID6": (1e-05, 100000.0),
    "beta_typeIDwt_ExpID4": (1e-05, 100000.0),
    "init_Bac": (1e-20, 100000.0),
    "kdegi_typeIDT1": (1e-05, 100000.0),
    "kdegi_typeIDT3": (1e-05, 100000.0),
    "kdegi_typeIDT5": (1e-05, 100000.0),
    "kdegi_typeIDwt": (1e-05, 100000.0),
    "kdim_typeIDT1": (1e-05, 100000.0),
    "kdim_typeIDT3": (1e-05, 100000.0),
    "kdim_typeIDT5": (1e-05, 100000.0),
    "kdim_typeIDwt": (1e-05, 100000.0),
    "ksyn_typeIDT1": (1e-05, 100000.0),
    "ksyn_typeIDT3": (1e-05, 100000.0),
    "ksyn_typeIDT5": (1e-05, 100000.0),
    "ksyn_typeIDwt": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID1": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID2": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID3": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID4": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID5": (1e-05, 100000.0),
    "tau_typeIDT1_ExpID6": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID1": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID2": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID3": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID4": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID5": (1e-05, 100000.0),
    "tau_typeIDT3_ExpID6": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID1": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID2": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID3": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID4": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID5": (1e-05, 100000.0),
    "tau_typeIDT5_ExpID6": (1e-05, 100000.0),
    "tau_typeIDwt_ExpID4": (1e-05, 100000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Beer_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 70 parameters (and two profiled standard deviations) to the 27,132 measurements of 19 conditions."""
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
        groups={"Beer": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Beer_loss_config, "weight": 1.0, "sigma_block": "Beer"}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Beer = _build_Beer_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. share_models: the 19 conditions compile to one AMICI model. No Levenberg-Marquardt: it needs every sigma
# declared, and PEtab estimates two.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True}
OPTIMIZATION_Beer_amici = _build_Beer_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
