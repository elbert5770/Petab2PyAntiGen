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


# What PEtab estimates (parameters.tsv): 72 parameters, all on a log10 scale, besides the 12 noise parameters of the gene observables (profiled out):
# the receptor and SMAD rates, the three SMAD totals, the three complexes' formation constants (1e-8 .. 1e3) and 12 x 5 gene parameters (turnover and the
# activation and inhibition by the three complexes that PEtab does not fix at 0).
RATES = (
    "Rec_act", "S2tot", "S3tot", "S4tot", "S_dephos", "S_dephosphos", "S_phos", "init_Rec", "pRec_degind",
)
COMPLEX_RATES = (
    "k_233", "k_234", "k_244",
)
GENE = (
    "geneA_act1", "geneA_act2", "geneA_inh2", "geneA_inh3", "geneA_turn", "geneB_act1", "geneB_act2", "geneB_act3", "geneB_inh2", "geneB_inh3",
    "geneB_turn", "geneC_act1", "geneC_inh2", "geneC_inh3", "geneC_turn", "geneD_act1", "geneD_act2", "geneD_inh2", "geneD_inh3", "geneD_turn",
    "geneE_act2", "geneE_act3", "geneE_inh1", "geneE_inh2", "geneE_inh3", "geneE_turn", "geneF_act1", "geneF_act2", "geneF_act3", "geneF_inh1",
    "geneF_turn", "geneG_act1", "geneG_act2", "geneG_inh2", "geneG_inh3", "geneG_turn", "geneH_act2", "geneH_act3", "geneH_inh1", "geneH_inh2",
    "geneH_inh3", "geneH_turn", "geneI_act1", "geneI_inh2", "geneI_inh3", "geneI_turn", "geneJ_inh1", "geneJ_inh2", "geneJ_inh3", "geneJ_turn",
    "geneK_act1", "geneK_act2", "geneK_inh2", "geneK_inh3", "geneK_turn", "geneL_act2", "geneL_inh1", "geneL_inh2", "geneL_inh3", "geneL_turn",
)
BOUNDS = {**{n: (1e-5, 1e3) for n in RATES + GENE}, **{n: (1e-8, 1e3) for n in COMPLEX_RATES}}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Lucarelli_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 72 parameters (and the 12 profiled sigmas) to the 1,755 measurements of 16 conditions."""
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
        groups={"Lucarelli": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Lucarelli_loss_config, "weight": 1.0, "sigma_block": "all"}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Lucarelli = _build_Lucarelli_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. One compiled model serves all 16 conditions (share_models)
# and each is differentiated only with respect to the parameters that can reach what it measured (prune_sensitivities). No Levenberg-Marquardt: the sigmas of
# the genes are estimated.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True, "prune_sensitivities": True}
OPTIMIZATION_Lucarelli_amici = _build_Lucarelli_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
