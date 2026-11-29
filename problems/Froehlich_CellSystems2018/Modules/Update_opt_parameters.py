# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# None here: every fitted parameter is a parameter of the model (the scale of each cell line too), and every species starts at 0.

def update_opt_no_parameters(r, replicate, parameters):
    return
