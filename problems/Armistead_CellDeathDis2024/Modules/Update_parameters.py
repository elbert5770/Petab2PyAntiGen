# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's values (data/Armistead_CellDeathDis2024_conditions.csv, put in the replicate by Experiment.py) are numbers: the switch S_on and the four starting concentrations. The starting
# concentrations are the model's parameters init_<species> and the species themselves (RoadRunner starts from the species; AMICI from the expressions in the InitialConditions file).

SPECIES = ["Sphinga", "Cer", "Sphingo", "S1P"]


def update_Armistead(r, replicate):
    r["S_on"] = replicate["S_on"]
    for s in SPECIES:
        r[f"init_{s}"] = replicate[s]
        r[f"{s}_Cell"] = replicate[s] * r["V_Cell"]
