# Events.py: the SBML's one event, which sets the uninfected cells to 0 when they fall below U_extinction (1e-8): a state-triggered event.

def generate_no_events(replicate, df_dict):
    return ''


def Liu_events(replicate, df_dict):
    return "at (U_Tumor < U_extinction): U_Tumor = 0"
