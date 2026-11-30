# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's values (data/Bertozzi_PNAS2020_conditions.csv, put in the replicate by Experiment.py): N_ is a number; I0_, R0_ and gamma_ name an estimated parameter of the state (I0_CA, ...), set here
# at its start value and by Update_opt_parameters.py at every step of a fit. The initial amounts are the SBML's initial assignments, I = I0_ and S = N_ - I0_: set on the species too (RoadRunner evaluates the
# assignment when the model loads; the engine's order is reset, then this, then the fitted values).

COLUMNS = ["N_", "I0_", "R0_", "gamma_"]


def _number(token):
    try:
        return float(token)
    except ValueError:
        return None


def apply(r, values):
    """Set the model parameters and the two species that depend on them (``values``: column -> number)."""
    for column, value in values.items():
        r[column] = value
    r["I__Compartment"] = values["I0_"]
    r["S__Compartment"] = values["N_"] - values["I0_"]


def current(r, replicate, parameters=None):
    """The condition's numbers: a number as it is, a name as the fitted value (``parameters``) or the model's start value."""
    out = {}
    for column in COLUMNS:
        token = replicate[column]
        number = _number(token)
        out[column] = number if number is not None else (parameters or {}).get(token, r[token])
    return out


def update_Bertozzi(r, replicate):
    apply(r, current(r, replicate))
