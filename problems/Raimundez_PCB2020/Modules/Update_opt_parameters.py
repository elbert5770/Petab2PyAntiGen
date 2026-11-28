# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# None here: every fitted parameter is a parameter of the model (the observable scales s_<dataset> too), and every initial amount is 0.

def update_opt_no_parameters(r, experiment, parameters):
    return
