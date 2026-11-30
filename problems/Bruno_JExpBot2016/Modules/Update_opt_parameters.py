# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# A condition's initial amount or multiplier that is an estimated parameter of PEtab (init_bcar1 in the second condition, init_bcar2 in the third, szea ...) is the model's init_bcar / kb1_multiplier ...
# of that replicate: set here, from the fitted value. AMICI gets the dependence from the engine's replay of this hook.
from .Update_parameters import COLUMNS, _number, set_column


def update_opt_Bruno(r, replicate, parameters):
    for column in COLUMNS:
        token = replicate[column]
        if _number(token) is None:
            set_column(r, column, parameters.get(token, r[token]))
