import os
from dataclasses import dataclass, field

import pandas as pd

from .Data import load_conditions
from .Loss_config import *
from AntiGen_paths import MODEL_NAME, REPO_ROOT
from antimony_modules.Signaling.egfr_met_erk_akt_Raimundez_PCB2020 import observable_ids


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


# What PEtab estimates (parameters.tsv): 136 parameters, 134 of them here (KD_METinh and kdim_MMETinh belong to the MET inhibitor, which is off in
# every condition, so they change nothing). Grouped by (scale, bounds); the 79 scales s_<dataset> are one more family (log10, 1e-5 .. 1e3).
LOG_WIDE = (  # log10, 1e-05 .. 1000: 24 parameters
    "ka_AKT__MKN1", "ka_MAPK__MKN1", "ka_PI3K__basal", "ka_PI3K__pEGFR_EGF_2", "ka_RAS__basal__MKN1", "ka_RAS__pEGFR_EGF_2__MKN1",
    "kbin_EGFR_CET", "kbin_EGFR_EGF", "kdeg_membran__MKN1", "kdeg_pEGFR_EGF_2_i__MKN1", "kdim_EGFR_EGF", "kdim_MMET", "kdim_MMET_EGFR",
    "kexp_pEGFR_EGF_2_i__MKN1", "ki_AKT__MKN1", "ki_MAPK", "ki_PI3K__MKN1", "ki_RAS__MKN1", "kpho_EGFR_EGF", "kpho_MMET", "kpho_MMET_EGFR",
    "ksyn_MMET__HS746T_fm", "xi_kpho_MMET", "xi_kpho_MMET_EGFR",
)
LOG_NARROW = (  # log10, 0.001 .. 1000: 15 parameters
    "KD_EGFR_CET", "KD_EGFR_EGF", "kimp_pEGFR_EGF_2__MKN1", "xi_ka_PI3K_pMMET_2", "xi_ka_PI3K_pMMET_pEGFR", "xi_ka_RAS_pMMET_2",
    "xi_ka_RAS_pMMET_pEGFR", "xi_kdeg_pMMET_2_i", "xi_kdeg_pMMET_pEGFR_i", "xi_kdim_MMET", "xi_kdim_MMET_EGFR", "xi_kexp_pMMET_2_i",
    "xi_kexp_pMMET_pEGFR_i", "xi_kimp_pMMET_2", "xi_kimp_pMMET_pEGFR",
)
LIN_DELTA = (  # lin, -3 .. 3: 15 parameters
    "d_AKTtotal__MKN1_2_HS746T", "d_AKTtotal__fm_2_hm", "d_MAPKtotal__MKN1_2_HS746T", "d_MAPKtotal__fm_2_hm", "d_MPI3Ktotal__fm_2_hm",
    "d_PI3Ktotal__fm_2_hm", "d_RAStotal__MKN1_2_HS746T", "d_RAStotal__fm_2_hm", "d_kdeg_membran__MKN1_2_HS746T",
    "d_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T", "d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T", "d_kimp_pEGFR_EGF_2__MKN1_2_HS746T",
    "d_ksyn_EGFR__MKN1_2_HS746T", "d_ksyn_EGFR__fm_2_hm", "d_ksyn_MMET__fm_2_hm",
)
LOG_UNIT = (  # log10, 0.001 .. 1: 1 parameters
    "xi_ki_MPI3K",
)
BOUNDS = {**{n: (1e-5, 1e3) for n in LOG_WIDE}, **{n: (1e-3, 1e3) for n in LOG_NARROW}, **{n: (-3.0, 3.0) for n in LIN_DELTA},
          **{n: (1e-3, 1.0) for n in LOG_UNIT}, **{f"s_{o}": (1e-5, 1e3) for o in observable_ids()}}
LINEAR = set(LIN_DELTA)

# PEtab's priors on the estimated parameters. The 17 normal ones are on a log10 parameter (parameterScaleNormal: mean and sd in decades), the 15 Laplace
# ones on a linear one (location 0, scale 3). They are the engine's ``analytic_gradient["priors"]``, so only the AMICI route has them.
LOGNORMAL = {  # (mean in decades, sd in decades)
    "KD_EGFR_CET": (-0.4089, 0.2),
    "KD_EGFR_EGF": (0.301, 0.2),
    "ki_AKT__MKN1": (1.9542, 0.2),
    "kimp_pEGFR_EGF_2__MKN1": (-0.6021, 0.2),
    "xi_ka_PI3K_pMMET_2": (0.0, 3.0),
    "xi_ka_PI3K_pMMET_pEGFR": (0.0, 3.0),
    "xi_ka_RAS_pMMET_2": (0.0, 3.0),
    "xi_ka_RAS_pMMET_pEGFR": (0.0, 3.0),
    "xi_kdeg_pMMET_2_i": (0.0, 3.0),
    "xi_kdeg_pMMET_pEGFR_i": (0.0, 3.0),
    "xi_kdim_MMET": (0.0, 3.0),
    "xi_kdim_MMET_EGFR": (0.0, 3.0),
    "xi_kexp_pMMET_2_i": (0.0, 3.0),
    "xi_kexp_pMMET_pEGFR_i": (0.0, 3.0),
    "xi_ki_MPI3K": (-1.0, 3.0),
    "xi_kimp_pMMET_2": (0.0, 3.0),
    "xi_kimp_pMMET_pEGFR": (0.0, 3.0),
}
LAPLACE = {n: (0.0, 3.0) for n in (  # (location, scale)
    "d_AKTtotal__MKN1_2_HS746T", "d_AKTtotal__fm_2_hm", "d_MAPKtotal__MKN1_2_HS746T", "d_MAPKtotal__fm_2_hm", "d_MPI3Ktotal__fm_2_hm",
    "d_PI3Ktotal__fm_2_hm", "d_RAStotal__MKN1_2_HS746T", "d_RAStotal__fm_2_hm", "d_kdeg_membran__MKN1_2_HS746T",
    "d_kdeg_pEGFR_EGF_2_i__MKN1_2_HS746T", "d_kexp_pEGFR_EGF_2_i__MKN1_2_HS746T", "d_kimp_pEGFR_EGF_2__MKN1_2_HS746T",
    "d_ksyn_EGFR__MKN1_2_HS746T", "d_ksyn_EGFR__fm_2_hm", "d_ksyn_MMET__fm_2_hm",
)}
PRIORS = ([{"param": n, "ref": 10 ** m, "sigma": sd, "side": "both"} for n, (m, sd) in LOGNORMAL.items()]
          + [{"param": n, "ref": m, "sigma": b, "kind": "laplace"} for n, (m, b) in LAPLACE.items()])


def _nominal():
    """Start values: the model's own parameter values (antimony_models/<Model>/..._parameters.csv)."""
    df = pd.read_csv(os.path.join(REPO_ROOT, "antimony_models", MODEL_NAME, f"{MODEL_NAME}_parameters.csv"))
    return dict(zip(df["Parameter"], df["Value"].astype(float)))


def _build_Raimundez_fit(method="Nelder-Mead", optimizer_kwargs=None):
    """Fit PEtab's 134 parameters to the 627 measurements of 170 conditions, a sigma declared on every point."""
    nominal = _nominal()
    names = list(BOUNDS)
    return Optimization(
        param_names=names,
        x0={n: nominal[n] for n in names},
        bounds=dict(BOUNDS),
        method=method,
        optimizer_kwargs=optimizer_kwargs or {"options": {"maxiter": 20000, "maxfev": 20000}},
        group_normalization="sum_over_groups",
        parameter_scale={n: "lin" if n in LINEAR else "log10" for n in names},
        groups={"Raimundez": {"group_weight": 1.0, "loss_elements": [
            {"simulation": row["condition"], "loss_config": Raimundez_loss_config, "weight": 1.0}
            for row in load_conditions().to_dict("records")]}},
        passive_simulations=[],
    )


OPTIMIZATION_Raimundez = _build_Raimundez_fit()

# The same fit on AMICI: analytic_gradient makes AMICI the backend, and L-BFGS-B uses its gradient. The priors are part of it. No Levenberg-Marquardt:
# a Laplace prior is not a sum of squares (the engine refuses it there).
# share_models: the 170 conditions compile to a handful of AMICI models (cell line and medium, and which inputs an event sets), not one each.
GRADIENT = {"rtol": 1e-8, "atol": 1e-10, "retry": [[1e-6, 1e-8], [1e-5, 1e-7], [1e-4, 1e-6]], "priors": PRIORS, "share_models": True, "prune_sensitivities": True}
OPTIMIZATION_Raimundez_amici = _build_Raimundez_fit(
    method="L-BFGS-B", optimizer_kwargs={"analytic_gradient": GRADIENT, "options": {"maxiter": 2000}})


def get_OPTIMIZATION(name):
    """Returns a single Optimization configuration by name."""
    return globals().get(name)
