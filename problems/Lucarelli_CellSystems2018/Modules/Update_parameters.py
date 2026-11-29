# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# A PEtab condition sets the TGF-beta dose and what SMAD2, SMAD3 and SMAD4 start at: a number, or the fitted total (S2tot, S3tot, S4tot). The dose and the
# numbers are parameters of the model, and so are the three flags that say "the total" (data/Lucarelli_CellSystems2018_conditions.csv, put in the replicate by
# Experiment.py); the initial amounts are expressions of them (InitialConditions.csv, which AMICI differentiates). RoadRunner is given the amounts here, at the
# model's own parameter values, and again by update_opt_Lucarelli at every step of a fit.
from .Update_opt_parameters import update_opt_Lucarelli


def update_Lucarelli(r, replicate):
    r["init_TGFb"] = replicate["init_TGFb"]
    for n in "234":
        r[f"S{n}_from_total"] = replicate[f"S{n}_from_total"]
        r[f"init_S{n}"] = replicate[f"init_S{n}"]
    update_opt_Lucarelli(r, replicate, {})
