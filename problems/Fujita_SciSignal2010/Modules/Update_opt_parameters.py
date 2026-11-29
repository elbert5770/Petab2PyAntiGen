# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The initial amounts of the receptor, Akt and S6 are fitted parameters (PEtab: EGFR = init_EGFR ...). A species is not a parameter, so this sets them;
# AMICI gets the expressions from the InitialConditions file.

def update_opt_Fujita(r, replicate, parameters):
    for species, name in (("EGFR_Cell", "init_EGFR"), ("Akt_Cell", "init_AKT"), ("S6_Cell", "init_S6")):
        r[species] = parameters.get(name, r[name])
