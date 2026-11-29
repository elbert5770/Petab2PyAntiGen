# Update_opt_parameters.py: called at every optimization step, to move what depends on a fitted parameter.
# Every species starts at PEtab's parameter ic_wt_<compartment>__<species> (124 of them, 97 estimated): an initial assignment for AMICI (the InitialConditions file
# holds the parameter's name, so AMICI differentiates through it) and, for RoadRunner, the species set here from the parameter's current value.
from antimony_modules.CellCycle.cell_cycle_Lang_PLOSComputBiol2024 import SPECIES, ic_parameter, species_ids


def update_opt_Lang(r, replicate, parameters):
    for alias, comp, sid in species_ids():
        p = ic_parameter(alias, comp)
        r[sid] = parameters.get(p, r[p])
