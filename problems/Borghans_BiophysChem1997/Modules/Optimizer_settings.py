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


# What PEtab estimates (parameters.tsv): 22 parameters (and the noise parameter sigma, which the engine profiles out). Nineteen are on a log10 scale in 1e-3 .. 1e5: the rate constants and
# half-saturation constants of the oscillator, the Hill coefficient n_par, the stimulus beta_par, and the offset and scale of the observable. The three initial amounts are on a linear scale in 0 .. 1.
LINEAR = ("init_A_state", "init_Y_state", "init_Z_state")
BOUNDS = {
    "K2": (0.001, 100000.0),
    "K_par": (0.001, 100000.0),
    "Ka": (0.001, 100000.0),
    "Kd": (0.001, 100000.0),
    "Kf": (0.001, 100000.0),
    "Kp": (0.001, 100000.0),
    "Ky": (0.001, 100000.0),
    "Kz": (0.001, 100000.0),
    "Vd": (0.001, 100000.0),
    "Vm2": (0.001, 100000.0),
    "Vm3": (0.001, 100000.0),
    "Vp": (0.001, 100000.0),
    "beta_par": (0.001, 100000.0),
    "epsilon_par": (0.001, 100000.0),
    "init_A_state": (0.0, 1.0),
    "init_Y_state": (0.0, 1.0),
    "init_Z_state": (0.0, 1.0),
    "n_par": (0.001, 100000.0),
    "offset": (0.001, 100000.0),
    "scale": (0.001, 100000.0),
    "v0": (0.001, 100000.0),
    "v1": (0.001, 100000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Borghans_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 22 parameters (and one profiled sigma) to the 111 measurements of cytosolic calcium."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: min(max(nominal[n], BOUNDS[n][0]), BOUNDS[n][1]) for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale={n: "lin" if n in LINEAR else "log10" for n in names},
        groups={"Borghans": {"group_weight": 1.0, "loss_elements": [
            {"simulation": "model1_data1", "loss_config": Borghans_loss_config, "weight": 1.0}]}},
        passive_simulations=[],
    )


OPTIMIZATION_Borghans = _build_Borghans_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. No Levenberg-Marquardt: it needs every sigma declared, and PEtab estimates one.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Borghans_amici = _build_Borghans_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
