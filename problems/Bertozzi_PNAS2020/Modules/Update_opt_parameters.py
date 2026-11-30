# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The state's I0_, R0_ and gamma_ are the model's parameters of that name in this replicate (PEtab's condition: R0_ = R0_CA ...): set here from the fitted values, with the species that start from them.
# AMICI gets the dependence from the engine's replay of this hook and from the initial assignments in the InitialConditions file.
from .Update_parameters import apply, current


def update_opt_Bertozzi(r, replicate, parameters):
    apply(r, current(r, replicate, parameters))
