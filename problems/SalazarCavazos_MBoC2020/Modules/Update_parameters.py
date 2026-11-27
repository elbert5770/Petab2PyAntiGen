# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The four conditions differ in the EGF in the medium (data/SalazarCavazos_MBoC2020_conditions.csv, put in the replicate by Experiment.py):
# PEtab's initial assignment EGF = EGFconc * NA * Vextra, with the concentration in M, becomes molecules. It is set on the species, not on
# a parameter: RoadRunner evaluates an initial assignment when the model is loaded.

def update_Salazar(r, replicate):
    r["EGF_C1"] = replicate["EGFconc"] * r["NA"] * r["Vextra"]
