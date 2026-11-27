# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The free GRB2 and SHC1 are initial amounts that PEtab computes from two fitted totals (GRB2_f * GRB2_total * f, SHC1_total * f);
# a species is not a parameter, so this sets it for RoadRunner (AMICI differentiates the initial assignment in InitialConditions.csv).

def update_opt_Salazar(r, replicate, parameters):
    get = lambda name: parameters.get(name, r[name])
    r["GRB2_C1"] = get("GRB2_f") * get("GRB2_total__FREE") * get("f")
    r["SHC1_C1"] = get("SHC1_total__FREE") * get("f")
