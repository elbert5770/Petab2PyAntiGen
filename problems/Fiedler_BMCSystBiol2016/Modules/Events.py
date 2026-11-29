from .Solver_settings import T_PREEQUIL

# What each PEtab condition does after the pre-equilibration, which has every inhibitor off: PEtab's SBML has them on from t = 0 (and starts at the uninhibited steady state), so each inhibitor
# that a condition has is set by an event at the end of the pre-equilibration.

INPUTS = ("Sorafenib", "UO126")


def switches(replicate):
    """The inhibitors this condition has."""
    return [name for name in INPUTS if replicate[name]]


def generate_no_events(replicate, df_dict):
    return ""


def Fiedler_events(replicate, df_dict):
    return "\n".join(f"at (time >= {T_PREEQUIL!r}): {name} = {float(replicate[name])!r}" for name in INPUTS if replicate[name])
