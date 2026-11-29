# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# A PEtab condition sets the virions outside the cell (V_ex: 50 or 1 per cell) and the protein synthesis rate k_syn_P (64800, or 0 with cycloheximide, which
# blocks translation: the condition that estimates the import). The virions are the species' initial amount, k_syn_P a parameter of the model
# (data/Laske_PLOSComputBiol2019_conditions.csv, put in the replicate by Experiment.py).

def update_Laske(r, replicate):
    r["V_ex_Cell"] = replicate["V_ex"]
    r["k_syn_P"] = replicate["k_syn_P"]
