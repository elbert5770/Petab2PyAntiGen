# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's six parameters (data/Beer_MolBioSystems2014_conditions.csv, put in the replicate by Experiment.py) are the NAMES of estimated parameters (Bacmax_typeIDT1_ExpID1, kdim_typeIDT1, ...): set
# here at their start values and by Update_opt_parameters.py at every step of a fit, so a plain simulation is complete too. The culture starts at the estimated init_Bac, a species as well as a parameter.

COLUMNS = ["Bacmax", "beta", "kdegi", "kdim", "ksyn", "tau"]


def apply(r, replicate, parameters=None):
    """Set the model's parameter of each column to the value of the estimated parameter the condition names (a fitted value from ``parameters``, else the start value), and the culture's initial amount."""
    fitted = parameters or {}
    for column in COLUMNS:
        token = replicate[column]
        r[column] = fitted.get(token, r[token])
    r["Bac_Medium"] = fitted.get("init_Bac", r["init_Bac"])


def update_Beer(r, replicate):
    apply(r, replicate)
