# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# The initial numbers of exposed, asymptomatic and symptomatic people are fitted fractions of the population (PEtab's initial assignments), and so are the
# susceptible and the cumulative cases that follow from them. A species is not a parameter, so this sets them; AMICI gets the expressions from the
# InitialConditions file.

def update_opt_Oliveira(r, replicate, parameters):
    pop = r["population"]
    e = parameters.get("exposed_init_concentration", r["exposed_init_concentration"])
    a = parameters.get("asymptomatic_init_concentration", r["asymptomatic_init_concentration"])
    s = parameters.get("symptomatic_init_concentration", r["symptomatic_init_concentration"])
    r["Exposed_Interior"] = e * pop
    r["Asymptomatic_Interior"] = a * pop
    r["Symptomatic_Interior"] = s * pop
    r["Susceptible_Interior"] = pop * (1 - a - e - s)
    r["Cumulative_cases_Interior"] = s * pop
