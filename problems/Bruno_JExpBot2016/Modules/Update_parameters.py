# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's initial amounts and rate multipliers (data/Bruno_JExpBot2016_conditions.csv, put in the replicate by Experiment.py): a number is set here; a name (an estimated parameter,
# init_bcar1, szea, ...) is set by Update_opt_parameters.py at every step of a fit and here at its start value, so a plain simulation is complete too.

COLUMNS = ["init_b10", "init_bcar", "init_bcry", "init_ohb10", "init_zea",
           "k5_multiplier", "kb1_multiplier", "kb2_multiplier", "kc1_multiplier", "kc2_multiplier", "kc4_multiplier"]


def _number(token):
    try:
        return float(token)
    except ValueError:
        return None


def set_column(r, column, value):
    """An initial amount is the model parameter init_<species> AND the species (RoadRunner evaluates the initial assignment when the model loads; the engine's order is reset, then this)."""
    r[column] = value
    if column.startswith("init_"):
        r[column[len("init_"):] + "_Cyt"] = value


def update_Bruno(r, replicate):
    for column in COLUMNS:
        token = replicate[column]
        number = _number(token)
        set_column(r, column, number if number is not None else r[token])
