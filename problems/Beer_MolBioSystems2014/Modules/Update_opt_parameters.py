# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# A condition's Bacmax, beta, kdegi, kdim, ksyn and tau are the model's parameters of that name in the replicate, set from the estimated parameters the condition names (PEtab's table); the culture
# starts at the fitted init_Bac. AMICI gets the dependence from the engine's replay of this hook and the initial assignment in the InitialConditions file.
from .Update_parameters import apply


def update_opt_Beer(r, replicate, parameters):
    apply(r, replicate, parameters)
