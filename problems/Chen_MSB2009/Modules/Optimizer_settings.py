import os
import re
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


# What PEtab estimates (parameters.tsv): 155 parameters, all on a log10 scale: 152 rate constants (bounds 1e-5 to 1e3, or from a tenth of the nominal value when that is below 1e-5) and the
# three totals that scale the observables (AKT_t, EGFR_t, ERK_t). The 33 rate constants with nominal value 0 (lin scale, bounds -5 to 3) are fixed.
TOTALS = {"AKT_t": (1e-5, 9049999.99999994), "EGFR_t": (1e-5, 10800000.0), "ERK_t": (1e-5, 6949999.99999995)}
FIXED_AT_ZERO = 33


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _estimated():
    """The fitted parameters and their PEtab bounds: every ``k...`` / ``kd...`` rate constant with a nominal value above 0, and the three totals."""
    nominal = _nominal()
    bounds = {n: (1e-5 if v >= 1e-5 else float(f"{v / 10:.6g}"), 1000.0) for n, v in nominal.items() if re.fullmatch(r"kd?\d+\w*", n) and v > 0}
    bounds.update(TOTALS)
    return dict(sorted(bounds.items()))


BOUNDS = _estimated()


def _build_Chen_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 155 parameters to the 120 measurements of the four conditions, a sigma declared on each."""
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
        groups={"Chen": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Chen_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Chen = _build_Chen_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. The ramp that switches the ligand on makes CVODE sensitive to the tolerance: a ladder of
# looser ones is tried when an integration fails.
# The four conditions differ only in two parameter values (c1, c514), so they share one compiled model (the 500-state model with 155 sensitivity parameters takes minutes to compile).
GRADIENT = {"rtol": 1e-8, "atol": 1e-12, "retry": [[1e-6, 1e-9], [1e-5, 1e-8], [1e-4, 1e-7]], "share_models": True}
OPTIMIZATION_Chen_amici = _build_Chen_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
# Levenberg-Marquardt on AMICI: every sigma is declared (a number per measurement), as least squares needs.
OPTIMIZATION_Chen_lm = _build_Chen_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
