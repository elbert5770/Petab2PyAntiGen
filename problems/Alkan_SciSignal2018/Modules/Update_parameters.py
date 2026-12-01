# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's three numbers (data/Alkan_SciSignal2018_conditions.csv, put in the replicate by Experiment.py) are the drug levels, model parameters. The species that start above 0 (the SBML's initial
# assignments, from the fixed parameters init_*) are set here for RoadRunner; AMICI differentiates the expressions in the InitialConditions file.
from antimony_modules.Oncology.dna_damage_response_Alkan_SciSignal2018 import initial_amounts

COLUMNS = ["Dox_level", "Gem_level", "SN38_level"]
FIXED = ("init_Cells", "init_Cells_Cycle_G2_rel", "init_Cells_Cycle_S_rel", "init_Space")


def update_Alkan(r, replicate):
    for column in COLUMNS:
        r[column] = replicate[column]
    for species, amount in initial_amounts({name: r[name] for name in FIXED}).items():
        r[f"{species}_Well"] = amount * r["V_Well"]
