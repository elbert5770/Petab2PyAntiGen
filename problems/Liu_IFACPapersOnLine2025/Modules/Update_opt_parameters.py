# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The tumour starts at kappa / (1 + (kappa / U_ref - 1) exp(-rho)): an initial assignment of two fitted parameters, and the virus at the condition's u_2. A species
# is not a parameter, so this sets them for RoadRunner (AMICI differentiates the expression in InitialConditions.csv).
import math


def update_opt_Liu(r, replicate, parameters):
    kappa = parameters.get("kappa", r["kappa"])
    rho = parameters.get("rho", r["rho"])
    r["U_Tumor"] = kappa / (1 + (kappa / r["U_ref"] - 1) * math.exp(-rho))
    r["Virus_Tumor"] = replicate["u_2"]
