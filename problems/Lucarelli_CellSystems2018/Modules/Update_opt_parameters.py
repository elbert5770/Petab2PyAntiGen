# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The amounts the cells start with are the SBML's initial assignments (a concentration times the volume): the receptor from the fitted init_Rec, and
# each SMAD from the fitted total in the conditions that say so. A species is not a parameter, so this sets them for RoadRunner (AMICI differentiates the
# expressions in InitialConditions.csv).

def update_opt_Lucarelli(r, replicate, parameters):
    get = lambda name: parameters.get(name, r[name])
    V = r["V_Cell"]
    r["TGFb_Cell"] = replicate["init_TGFb"] * V
    r["Rec_Cell"] = get("init_Rec") * V
    for n in "234":
        start = get(f"S{n}tot") if replicate[f"S{n}_from_total"] else replicate[f"init_S{n}"]
        r[f"S{n}_Cell"] = start * V
