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


# What PEtab estimates (parameters.tsv): 113 parameters on log10 scales. The engine fits 103: the 27 rate constants, equilibrium levels and initial concentrations of the model, the 74 offsets and scales of the readouts,
# and sd_STAT5_au and sd_pSTAT5_socs3oe, the noise of the STAT5 blots, which enter the model's own noise rules. The other ten noise parameters are profiled out.
BOUNDS = {
    "CISEqc": (0.001, 10000.0),
    "CISEqcOE": (0.001, 1000.0),
    "CISInh": (0.001, 1000000000000.0),
    "CISRNADelay": (0.001, 1000.0),
    "CISRNATurn": (0.001, 1000.0),
    "CISTurn": (0.001, 1000.0),
    "EpoRActJAK2": (0.001, 10000.0),
    "EpoRCISInh": (0.001, 1000000.0),
    "EpoRCISRemove": (0.001, 1000.0),
    "JAK2ActEpo": (0.001, 1000000000.0),
    "JAK2EpoRDeaSHP1": (0.001, 10000.0),
    "SHP1ActEpoR": (0.001, 1000.0),
    "SHP1Dea": (0.001, 1000.0),
    "SHP1ProOE": (0.001, 1000.0),
    "SOCS3Eqc": (0.001, 1000.0),
    "SOCS3EqcOE": (0.001, 1000.0),
    "SOCS3Inh": (0.001, 1000.0),
    "SOCS3RNADelay": (0.001, 1000.0),
    "SOCS3RNATurn": (0.001, 1000.0),
    "SOCS3Turn": (0.001, 10000.0),
    "STAT5ActEpoR": (0.001, 1000.0),
    "STAT5ActJAK2": (0.001, 1000.0),
    "STAT5Exp": (0.001, 1000.0),
    "STAT5Imp": (0.001, 1000.0),
    "init_EpoRJAK2": (0.001, 1000.0),
    "init_SHP1": (0.001, 1000.0),
    "init_STAT5": (0.001, 1000.0),
    "offset_CIS_actd": (0.001, 1000.0),
    "offset_CIS_cisoe": (0.001, 1000.0),
    "offset_CIS_long": (0.001, 1000.0),
    "offset_CIS_shp1oe": (0.001, 1000.0),
    "offset_CIS_socs3oe": (0.001, 1000.0),
    "offset_SOCS3_cisoe": (0.001, 1000.0),
    "offset_SOCS3_long": (0.001, 1000.0),
    "offset_SOCS3_socs3oe": (0.001, 1000.0),
    "offset_pEpoR_actd": (0.001, 1000.0),
    "offset_pEpoR_cisoe": (0.001, 1000.0),
    "offset_pEpoR_cisoe_pepor": (0.001, 1000.0),
    "offset_pEpoR_dr30": (0.001, 1000.0),
    "offset_pEpoR_dr7": (0.001, 1000.0),
    "offset_pEpoR_fine": (0.001, 1000.0),
    "offset_pEpoR_long": (0.001, 1000.0),
    "offset_pEpoR_shp1oe": (0.001, 1000.0),
    "offset_pEpoR_socs3oe": (0.001, 1000.0),
    "offset_pJAK2_actd": (0.001, 1000.0),
    "offset_pJAK2_cisoe": (0.001, 1000.0),
    "offset_pJAK2_dr30": (0.001, 1000.0),
    "offset_pJAK2_dr7": (0.001, 1000.0),
    "offset_pJAK2_fine": (0.001, 1000.0),
    "offset_pJAK2_long": (0.001, 1000.0),
    "offset_pJAK2_shp1oe": (0.001, 1000.0),
    "offset_pJAK2_socs3oe": (0.001, 1000.0),
    "offset_pSTAT5_actd": (0.001, 1000.0),
    "offset_pSTAT5_cisoe": (0.001, 1000.0),
    "offset_pSTAT5_conc": (0.001, 1000.0),
    "offset_pSTAT5_long": (0.001, 1000.0),
    "offset_pSTAT5_shp1oe": (0.001, 1000.0),
    "offset_pSTAT5_socs3oe": (0.001, 1000.0),
    "scale1_CIS_dr90": (0.001, 1000.0),
    "scale2_CIS_dr90": (0.001, 1000.0),
    "scale_CISRNA_foldA": (0.001, 1000.0),
    "scale_CISRNA_foldB": (0.001, 1000.0),
    "scale_CISRNA_foldC": (0.001, 1000.0),
    "scale_CIS_actd": (0.001, 1000.0),
    "scale_CIS_cisoe": (0.001, 1000.0),
    "scale_CIS_long": (0.001, 1000.0),
    "scale_CIS_shp1oe": (0.001, 1000.0),
    "scale_CIS_socs3oe": (0.001, 1000.0),
    "scale_SHP1_shp1oe": (0.001, 1000.0),
    "scale_SOCS3RNA_foldA": (0.001, 1000.0),
    "scale_SOCS3RNA_foldB": (0.001, 1000.0),
    "scale_SOCS3RNA_foldC": (0.001, 1000.0),
    "scale_SOCS3_cisoe": (0.001, 1000.0),
    "scale_SOCS3_long": (0.001, 1000.0),
    "scale_SOCS3_socs3oe": (0.001, 1000.0),
    "scale_pEpoR_actd": (0.001, 1000.0),
    "scale_pEpoR_cisoe": (0.001, 1000.0),
    "scale_pEpoR_cisoe_pepor": (0.001, 1000.0),
    "scale_pEpoR_dr30": (0.001, 1000.0),
    "scale_pEpoR_dr7": (0.001, 1000.0),
    "scale_pEpoR_fine": (0.001, 1000.0),
    "scale_pEpoR_long": (0.001, 1000.0),
    "scale_pEpoR_shp1oe": (0.001, 1000.0),
    "scale_pEpoR_socs3oe": (0.001, 1000.0),
    "scale_pJAK2_actd": (0.001, 1000.0),
    "scale_pJAK2_cisoe": (0.001, 1000.0),
    "scale_pJAK2_dr30": (0.001, 1000.0),
    "scale_pJAK2_dr7": (0.001, 1000.0),
    "scale_pJAK2_fine": (0.001, 1000.0),
    "scale_pJAK2_long": (0.001, 1000.0),
    "scale_pJAK2_shp1oe": (0.001, 1000.0),
    "scale_pJAK2_socs3oe": (0.001, 1000.0),
    "scale_pSTAT5_actd": (0.001, 1000.0),
    "scale_pSTAT5_cisoe": (0.001, 1000.0),
    "scale_pSTAT5_dr10": (0.001, 1000.0),
    "scale_pSTAT5_long": (0.001, 1000.0),
    "scale_pSTAT5_shp1oe": (0.001, 1000.0),
    "scale_pSTAT5_socs3oe": (0.001, 1000.0),
    "scale_tSTAT5_actd": (0.001, 1000.0),
    "scale_tSTAT5_long": (0.001, 1000.0),
    "scale_tSTAT5_shp1oe": (0.001, 1000.0),
    "sd_STAT5_au": (0.001, 1000.0),
    "sd_pSTAT5_socs3oe": (0.001, 1000.0),
}

# PEtab's one prior: parameterScaleNormal on init_EpoRJAK2, mean 0.599470870492697 and sd 0.193459292722329 (decades).
PRIORS = [{"param": "init_EpoRJAK2", "ref": 10 ** 0.599470870492697, "sigma": 0.193459292722329, "side": "both"}]


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Bachmann_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 103 parameters (and ten profiled noise parameters) to the 541 measurements of 36 conditions."""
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
        groups={"Bachmann": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Bachmann_loss_config, "weight": 1.0, "sigma_block": "Bachmann"}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Bachmann = _build_Bachmann_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient (and PEtab's prior). share_models: the 36 conditions compile to one AMICI model. No Levenberg-Marquardt:
# it needs every sigma declared, and ten are profiled.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "priors": PRIORS, "share_models": True}
OPTIMIZATION_Bachmann_amici = _build_Bachmann_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
