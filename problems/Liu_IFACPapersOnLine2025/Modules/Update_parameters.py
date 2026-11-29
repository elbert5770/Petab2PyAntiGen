# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition sets the virus the tumour starts with, u_2 (data/Liu_IFACPapersOnLine2025_conditions.csv, put in the replicate by Experiment.py): a parameter,
# and the amount of virus (the initial assignment Virus = u_2). RoadRunner is given the amounts here and by update_opt_Liu at every step of a fit.
from .Update_opt_parameters import update_opt_Liu


def update_Liu(r, replicate):
    r["u_2"] = replicate["u_2"]
    update_opt_Liu(r, replicate, {})
