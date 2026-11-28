import os
from dataclasses import dataclass, field

import pandas as pd

from .Data import load_conditions
from .Loss_config import *
from AntiGen_paths import MODEL_NAME, REPO_ROOT
from antimony_modules.Signaling.il13_jak2_stat5_Raia_CancerResearch2011 import noise_parameters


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


# What PEtab estimates (parameters.tsv): 39 parameters, all on a log10 scale between 1e-5 and 1e3, started at their nominal values: 18 rate constants
# and the initial recycling pool, five observable scales and the 16 noise parameters (sd_<observable>_abs and _rel; the sigma of every point is
# their rule in the model, see Modules/Loss_config.py). PEtab has no priors here.
RATES = ("CD274mRNA_production", "DecoyR_binding", "JAK2_p_inhibition", "JAK2_phosphorylation", "Kon_IL13Rec", "Rec_intern", "Rec_phosphorylation",
         "Rec_recycle", "SOCS3_accumulation", "SOCS3_degradation", "SOCS3_translation", "SOCS3mRNA_production", "STAT5_phosphorylation", "init_Rec_i",
         "pJAK2_dephosphorylation", "pRec_degradation", "pRec_intern", "pSTAT5_dephosphorylation")
SCALES = ("scaling_CD274mRNA", "scaling_IL13_cell", "scaling_SOCS3mRNA", "scaling_pIL4Ra", "scaling_pJAK2")
BOUNDS = {n: (1e-5, 1e3) for n in RATES + SCALES + tuple(noise_parameters())}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Raia_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 39 parameters (noise included) to the 205 measurements of 4 conditions."""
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
        groups={"Raia": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Raia_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Raia = _build_Raia_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient (through the noise too). No Levenberg-Marquardt: a
# sigma that moves with the parameters makes the loss not a sum of squares (the engine refuses it).
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]]}
OPTIMIZATION_Raia_amici = _build_Raia_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
