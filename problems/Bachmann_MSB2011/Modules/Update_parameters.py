# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's eight numbers (data/Bachmann_MSB2011_conditions.csv, put in the replicate by Experiment.py) are model parameters: the dose Epo, the switches ActD, CISoe and SOCS3oe and the
# starting multipliers of CIS, SOCS3 and SHP1 and the starting receptor-bound CIS. The species they start (the SBML's initial assignments: a concentration times the volume) are set here for RoadRunner
# at the model's own parameter values and by Update_opt_parameters.py at the fitted ones; AMICI differentiates the expressions in the InitialConditions file.

COLUMNS = ["ActD", "CISoe", "SOCS3oe", "Epo", "init_CIS_multiplier", "init_EpoRJAK2_CIS", "init_SHP1_multiplier", "init_SOCS3_multiplier"]


def apply(r, replicate, parameters=None):
    """Set the condition's parameters and the initial amounts of the species that start from them (concentration x volume), with the fitted values from ``parameters`` where there are any."""
    get = lambda name: (parameters or {}).get(name, r[name])                          # noqa: E731
    for column in COLUMNS:
        r[column] = replicate[column]
    cyt = r["V_Cyt"]
    r["EpoRJAK2_Cyt"] = get("init_EpoRJAK2") * cyt
    r["EpoRJAK2_CIS_Cyt"] = replicate["init_EpoRJAK2_CIS"] * cyt
    r["SHP1_Cyt"] = get("init_SHP1") * (replicate["init_SHP1_multiplier"] * get("SHP1ProOE") + 1) * cyt
    r["STAT5_Cyt"] = get("init_STAT5") * cyt
    r["CIS_Cyt"] = replicate["init_CIS_multiplier"] * get("CISEqc") * get("CISEqcOE") * cyt
    r["SOCS3_Cyt"] = replicate["init_SOCS3_multiplier"] * get("SOCS3EqcOE") * get("SOCS3Eqc") * cyt


def update_Bachmann(r, replicate):
    apply(r, replicate)
