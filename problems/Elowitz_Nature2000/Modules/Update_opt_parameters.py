# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The eight initial amounts are fitted parameters (PEtab: X_protein = init_X_protein ...). A species is not a parameter, so this sets them for RoadRunner; AMICI gets the expressions from the
# InitialConditions file.
from antimony_modules.GeneRegulation.repressilator_Elowitz_Nature2000 import species_of_initial_amounts


def update_opt_Elowitz(r, replicate, parameters):
    for species, name in species_of_initial_amounts().items():
        r[species] = parameters.get(name, r[name])
