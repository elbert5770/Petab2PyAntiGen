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


# What PEtab estimates (parameters.tsv): 21 parameters, all on a log10 scale between 1e-5 and 1e3: the repressor circuit's constants, the eight initial amounts, the reporter's and the
# readout's (background and scale), and the noise sigma (profiled out). Several nominal values sit on or next to a bound (KM, tps_repr, init_Y_mRNA).
PARAMETERS = ['KM', 'background', 'eff', 'eff_GFP', 'init_GFP', 'init_GFP_mRNA', 'init_X_mRNA', 'init_X_protein', 'init_Y_mRNA', 'init_Y_protein', 'init_Z_mRNA', 'init_Z_protein', 'n_Hill', 'scale', 'sigma', 'tau_mRNA', 'tau_mRNA_GFP', 'tau_prot', 'tau_prot_GFP', 'tps_active', 'tps_repr']
BOUNDS = {name: (1e-5, 1e3) for name in PARAMETERS if name != "sigma"}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Elowitz_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 20 model parameters (and the profiled sigma) to the log10 fluorescence at 58 times."""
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
        groups={"Elowitz": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "model1_data1", "loss_config": Elowitz_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Elowitz = _build_Elowitz_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: the sigma is estimated.
# One state is tiny (GFP starts at 3e-5): AMICI's tolerances have to be absolute-small too (see the Giordano_Nature2020 notes in the README); the retry ladder is kept as tight.
GRADIENT = {"rtol": 1e-10, "atol": 1e-14, "retry": [[1e-9, 1e-12], [1e-8, 1e-11]]}
OPTIMIZATION_Elowitz_amici = _build_Elowitz_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
