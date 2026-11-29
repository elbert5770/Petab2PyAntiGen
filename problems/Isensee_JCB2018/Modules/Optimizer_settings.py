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


# What PEtab estimates (parameters.tsv): 46 parameters, all on a log10 scale (the observable scales s_pRII_<dataset>, the sigmas' rho_ and s_global, the
# binding constants and the xi factors), with their bounds. The three "total" parameters and s_Calpha_<dataset> are fixed at 1.
BOUNDS = {
    "KD_Fsk": (1e-05, 1000.0),
    "KD_H89": (1e-05, 1000.0),
    "KD_IBMX": (1e-05, 1000.0),
    "KD_cAMP": (1e-05, 1000.0),
    "b_Calpha_global": (0.001, 1000.0),
    "b_pRII_global": (0.001, 1000.0),
    "kdeg_cAMP": (1e-05, 1000.0),
    "kdeg_cAMP_free": (1e-05, 1000.0),
    "kf_Fsk": (1e-05, 1000.0),
    "kf_H89": (1e-05, 1000.0),
    "kf_RII_2__RII_C_2": (1e-05, 100000.0),
    "kf_RII_C_2__RII_2": (1e-05, 1000.0),
    "kf_RII_C_2__RIIp_C_2": (1e-05, 1000.0),
    "kf_RIIp_2__RII_2": (1e-05, 1000.0),
    "kf_RIIp_C_2__RII_C_2": (1e-05, 1000.0),
    "kf_RIIp_cAMP_C_2__RIIp_2": (1e-05, 1000.0),
    "kf_cAMP": (1e-05, 1000.0),
    "ki_IBMX": (1e-05, 1000.0),
    "ki_Rp8_Br_cAMPS_pAB": (1e-05, 1000.0),
    "ki_Rp8_pCPT_cAMPS_pAB": (1e-05, 1000.0),
    "ki_Rp_cAMPS_pAB": (1e-05, 1000.0),
    "ki_Sp8_Br_cAMPS_AM": (1e-05, 1000.0),
    "ks_AC_cAMP": (1e-05, 1000.0),
    "rel_open": (1e-05, 1.0),
    "s_Calpha_global": (1000.0, 3162.27766016838),
    "s_pRII_JI09_150302_Drg345_343_CycNuc": (0.001, 1000.0),
    "s_pRII_JI09_150330_Drg350_348_CycNuc": (0.001, 1000.0),
    "s_pRII_JI09_150330_Drg353_351_CycNuc": (0.001, 1000.0),
    "s_pRII_JI09_151102_Drg421_418_Age": (0.001, 1000.0),
    "s_pRII_Western": (0.1, 100000.0),
    "s_pRII_global": (1000.0, 3162.27766016838),
    "rho_Calpha_Microscopy": (1e-05, 1000.0),
    "rho_pRII_Microscopy": (1e-05, 1000.0),
    "rho_pRII_Western": (1e-05, 1000.0),
    "xi_AC_cAMP_Fsk": (1e-05, 1000.0),
    "xi_b_Rp8_Br_cAMPS": (1e-05, 100000.0),
    "xi_b_Rp8_pCPT_cAMPS": (1e-05, 100000.0),
    "xi_b_Rp_cAMPS": (1e-05, 100000.0),
    "xi_b_Sp8_Br_cAMPS": (1e-05, 100000.0),
    "xi_kf_RII_2__RII_C_2": (1e-05, 1.0),
    "xi_kf_RII_C_2__RII_2": (1e-05, 100000.0),
    "xi_rel_open": (1e-05, 1.0),
    "xi_KD_Rp8_Br_cAMPS": (1e-05, 100000.0),
    "xi_KD_Rp8_pCPT_cAMPS": (1e-05, 100000.0),
    "xi_KD_Rp_cAMPS": (1e-05, 100000.0),
    "xi_KD_Sp8_Br_cAMPS": (1e-05, 100000.0),
}

# PEtab's priors (parameterScaleNormal: mean and sd in decades of the log10 parameter). They are the engine's ``analytic_gradient["priors"]``, so only the AMICI
# route has them.
LOGNORMAL = {
    "KD_Fsk": (0.845098040014257, 0.2),
    "KD_H89": (-1.318758762624413, 0.2),
    "KD_IBMX": (1.0, 0.2),
    "KD_cAMP": (0.462397997898956, 0.2),
    "b_Calpha_global": (2.0, 0.1),
    "b_pRII_global": (2.0, 0.1),
    "s_pRII_JI09_150302_Drg345_343_CycNuc": (0.0, 0.1),
    "s_pRII_JI09_150330_Drg350_348_CycNuc": (0.0, 0.1),
    "s_pRII_JI09_150330_Drg353_351_CycNuc": (0.0, 0.1),
    "s_pRII_JI09_151102_Drg421_418_Age": (0.0, 0.1),
    "xi_b_Rp8_Br_cAMPS": (0.0, 3.0),
    "xi_b_Rp8_pCPT_cAMPS": (0.0, 3.0),
    "xi_b_Rp_cAMPS": (0.0, 3.0),
    "xi_b_Sp8_Br_cAMPS": (0.0, 3.0),
    "xi_kf_RII_2__RII_C_2": (-1.742435698117109, 0.1),
    "xi_kf_RII_C_2__RII_2": (-0.062147906748844, 0.1),
    "xi_KD_Rp8_Br_cAMPS": (0.0, 3.0),
    "xi_KD_Rp8_pCPT_cAMPS": (0.0, 3.0),
    "xi_KD_Rp_cAMPS": (0.0, 3.0),
    "xi_KD_Sp8_Br_cAMPS": (0.0, 3.0),
}
PRIORS = [{"param": n, "ref": 10 ** m, "sigma": sd, "side": "both"} for n, (m, sd) in LOGNORMAL.items()]


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv), clipped into the bounds (two sit just outside)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Isensee_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's parameters to the 687 measurements of 123 conditions, the sigma of each point a rule of the model."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: min(max(nominal[n], BOUNDS[n][0]), BOUNDS[n][1]) for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale={n: "log10" for n in names},
        groups={"Isensee": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Isensee_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Isensee = _build_Isensee_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient (the priors are part of it).
# share_models: the 123 conditions compile to a handful of AMICI models (which inputs an event sets), not one each.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "priors": PRIORS, "share_models": True, "prune_sensitivities": True}
OPTIMIZATION_Isensee_amici = _build_Isensee_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
