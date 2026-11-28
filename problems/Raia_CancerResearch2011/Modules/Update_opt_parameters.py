# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The recycling pool Rec_i starts at the fitted concentration init_Rec_i (PEtab's initial assignment): an initial AMOUNT here, the concentration
# times the cytosol volume. A species is not a parameter, so this sets it; AMICI gets the expression from the InitialConditions file.

def update_opt_Raia(r, replicate, parameters):
    init_Rec_i = parameters.get("init_Rec_i", r["init_Rec_i"])
    r["Rec_i_Cyt"] = init_Rec_i * r["V_Cyt"]
