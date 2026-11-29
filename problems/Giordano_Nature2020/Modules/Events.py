# Events.py: none. The SBML has no events: the rate constants that change with the measures are piecewise rules of time (the module), which the engine resolves as
# discontinuities; the five prediction conditions only differ from day 50 on, after the data.

def generate_no_events(replicate, df_dict):
    return ''
