# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's two concentrations (data/Chen_MSB2009_conditions.csv, put in the replicate by Experiment.py): c1 is the EGF and c514 the heregulin of PEtab's SBML, parameters there as here.

def update_Chen(r, replicate):
    r["c1"] = replicate["c1"]
    r["c514"] = replicate["c514"]
