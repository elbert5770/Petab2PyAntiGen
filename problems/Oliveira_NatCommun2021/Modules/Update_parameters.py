# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# Oliveira_NatCommun2021 has one condition ("interior") and every value is in antimony_models/Oliveira_NatCommun2021/Oliveira_NatCommun2021_parameters.csv.
# PEtab's condition sets beta_2_multiplier = 0: the second transmission switch does nothing and is not in the model.

def update_no_parameters(r, replicate):
    return
