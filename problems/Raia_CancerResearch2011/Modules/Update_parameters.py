# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The four conditions differ in the IL-13 dose, il13_level = 0, 4, 20, 80 (data/Raia_CancerResearch2011_conditions.csv, put in the replicate by Experiment.py).

def update_Raia(r, replicate):
    r["il13_level"] = replicate["il13_level"]
