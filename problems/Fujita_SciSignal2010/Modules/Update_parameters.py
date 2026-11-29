# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# The condition's EGF concentration (data/Fujita_SciSignal2010_conditions.csv, put in the replicate by Experiment.py) is the parameter EGF: PEtab's rule
# EGF := piecewise(EGF_rate * time + EGF_0, time <= EGF_end, 0) is the constant EGF_0 over the 3600 s of the data (EGF_rate = 0, EGF_end = 3600).

def update_Fujita(r, replicate):
    r["EGF"] = replicate["EGF"]
