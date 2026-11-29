# Update_parameters.py: called once per replicate, after the model is built and before it is simulated.
# Okuonghae_ChaosSolitonsFractals2020 has one condition ("cond1") and every value is in the parameters file. PEtab's condition sets eps = delta = 0 (no
# intervention): the force of infection's factor (1 - eps) * (1 - delta) is 1 and is not in the model.

def update_no_parameters(r, replicate):
    return
