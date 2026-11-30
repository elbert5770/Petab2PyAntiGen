# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The initial amounts of the three species are fitted parameters (PEtab: Z_state = init_Z_state ...). A species is not a parameter, so this sets them for RoadRunner (the engine resets the model
# before it sets the fitted values); AMICI gets the expressions from the InitialConditions file.

def update_opt_Borghans(r, replicate, parameters):
    for species, name in (("Z_state_Cytosol", "init_Z_state"), ("Y_state_Intravesicular", "init_Y_state"), ("A_state_Cytosol", "init_A_state")):
        r[species] = parameters.get(name, r[name])
