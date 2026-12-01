# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The amounts the cells start with (init_EpoRJAK2, init_SHP1, init_STAT5, and CIS and SOCS3 from the equilibrium constants CISEqc * CISEqcOE ...) are fitted, so the species are set again for
# RoadRunner; AMICI differentiates the expressions in the InitialConditions file.
from .Update_parameters import apply


def update_opt_Bachmann(r, replicate, parameters):
    apply(r, replicate, parameters)
