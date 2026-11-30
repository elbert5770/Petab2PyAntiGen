# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# One condition that changes nothing (conditions.tsv has no column): the initial amounts (8090 naive cells, 1 pathogen) are in InitialConditions.csv.

def update_no_parameters(r, replicate):
    return
