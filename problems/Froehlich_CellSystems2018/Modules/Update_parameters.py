# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# A condition is a cell line and its drug / stimulus settings (data/Froehlich_CellSystems2018_conditions.csv, put in the replicate by Experiment.py): the cell line's 122 expression
# levels are parameters, and so is each constant species (the 23 that PEtab's conditions set).
from .Data import load_celllines


def update_Froehlich(r, replicate):
    for name, value in load_celllines().loc[replicate["cellline"]].items():
        r[name] = float(value)
    settings = replicate["settings"]
    for item in (settings.split() if isinstance(settings, str) else []):
        name, value = item.split("=")
        r[name] = float(value)
