# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The cell line and the medium of the condition (data/Raimundez_PCB2020_conditions.csv, put in the replicate by Experiment.py) are three flags that the
# rules of the model turn into the condition's rate constants and totals; the inputs are set by an event (Events.py).

def update_Raimundez(r, replicate):
    for name in ("HS746T", "MKN1", "hunger_medium"):
        r[name] = replicate[name]
