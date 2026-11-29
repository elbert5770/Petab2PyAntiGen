# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# None here: every fitted parameter is a parameter of the model (the observable scales s_pRII_<dataset> too), and the initial amounts are not fitted.

def update_opt_no_parameters(r, experiment, parameters):
    return
