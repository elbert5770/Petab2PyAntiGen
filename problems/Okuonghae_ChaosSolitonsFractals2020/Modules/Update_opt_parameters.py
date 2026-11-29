# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The initial numbers of exposed, asymptomatic and symptomatic people are fitted parameters (PEtab: exposed = exposed_start ...). A species is not a
# parameter, so this sets them; AMICI gets the expressions from the InitialConditions file.

def update_opt_Okuonghae(r, replicate, parameters):
    for species, name in (("exposed_Lagos", "exposed_start"), ("asymptomatic_Lagos", "asymptomatic_start"), ("symptomatic_Lagos", "symptomatic_start")):
        r[species] = parameters.get(name, r[name])
