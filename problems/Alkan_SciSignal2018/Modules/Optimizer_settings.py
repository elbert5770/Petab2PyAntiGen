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


# What PEtab estimates (parameters.tsv): 34 rate constants and probabilities of the model and the scales of the ten readouts, all on log10 scales. Many published values sit on a bound (the table's
# nominal values are the result of a fit): k_rep_hr, k_rep_s, p_h2ax_act_dnapk, p_h2ax_dea and p_p53_act_atr at their lower bounds, k_ssb_to_dsb_sn38 and p_mrna_exp_inh_dox at the upper ones.
BOUNDS = {
    "k_damage_dox_dsb": (1.0, 1000.0),
    "k_damage_gem_ssb": (1.0, 1000.0),
    "k_damage_sn38_ssb": (1.0, 1000.0),
    "k_death_reox": (0.01, 1.0),
    "k_dox_apo": (0.01, 0.1),
    "k_rep_hr": (1e-05, 1.0),
    "k_rep_nhej": (1e-05, 1.0),
    "k_rep_nhej_sat": (1e-05, 1.0),
    "k_rep_s": (1e-05, 1.0),
    "k_ssb_to_dsb": (1e-05, 1.0),
    "k_ssb_to_dsb_sn38": (1e-05, 1000.0),
    "kt": (0.1, 1.0),
    "p_atm_act_dsb": (0.01, 1.0),
    "p_atr_act_atm": (0.01, 1.0),
    "p_atr_act_ssb": (0.01, 1.0),
    "p_chk1_act": (0.01, 10.0),
    "p_chk1_dea_wip1": (0.01, 10.0),
    "p_chk2_act": (0.01, 10.0),
    "p_chk2_dea_wip1": (0.01, 10.0),
    "p_dnapk_act": (0.01, 10.0),
    "p_dnapk_dea_wip1": (0.01, 10.0),
    "p_h2ax_act_atm": (1e-05, 1000.0),
    "p_h2ax_act_atr": (1e-05, 1000.0),
    "p_h2ax_act_dnapk": (1e-05, 1000.0),
    "p_h2ax_dea": (1e-05, 1000.0),
    "p_mrna_exp_inh_dox": (1.0, 1000.0),
    "p_p21_mrna_turn": (0.01, 1.0),
    "p_p21_turn": (0.01, 1.0),
    "p_p53_act_atm": (0.01, 1.0),
    "p_p53_act_atr": (1e-05, 1.0),
    "p_p53_act_chk1": (1e-05, 1000.0),
    "p_p53_act_chk2": (1e-05, 1000.0),
    "p_wip1_mrna_turn": (0.1, 10.0),
    "p_wip1_turn": (0.1, 10.0),
    "scale_p21_mRNA_fold": (1e-05, 1000.0),
    "scale_patm_au": (1e-05, 1000.0),
    "scale_pchk1_au": (1e-05, 1000.0),
    "scale_pchk2_au": (1e-05, 1000.0),
    "scale_pdnapk_au": (1e-05, 1000.0),
    "scale_pp53_au": (1e-05, 1000.0),
    "scale_tp21_au": (1e-05, 1000.0),
    "scale_tp53_au": (1e-05, 1000.0),
    "scale_wip1_mRNA_fold": (1e-05, 1000.0),
    "scale_yh2ax_au": (1e-05, 1000.0),
}


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Alkan_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 44 parameters to the 1,733 measurements of 73 conditions."""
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
        groups={"Alkan": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Alkan_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Alkan = _build_Alkan_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. share_models: the 73 conditions compile to one AMICI model. Every sigma is declared, so the loss is a sum
# of squares and Levenberg-Marquardt is a route.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "share_models": True}
OPTIMIZATION_Alkan_amici = _build_Alkan_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})
OPTIMIZATION_Alkan_lm = _build_Alkan_fit(
    method="LM", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 1000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
