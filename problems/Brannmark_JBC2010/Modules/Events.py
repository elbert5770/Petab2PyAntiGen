from .Solver_settings import T_PREEQUIL

# What each PEtab condition does after the pre-equilibration, which has no insulin: PEtab's rule
#   insulin := insulin_dose_1 * piecewise(0, time - insulin_time_1 < 0, 1) + insulin_dose_2 * piecewise(0, time - insulin_time_2 < 0, 1)
# (the condition's own clock starts at 0) is the sum of two levels here, each set by an event at T_PREEQUIL + its time. A dose of 0 is no event.


def generate_no_events(replicate, df_dict):
    return ""


def doses(replicate):
    """The insulin steps this condition applies: (level parameter, dose, minutes after the start)."""
    return [(f"insulin_level_{k}", float(replicate[f"insulin_dose_{k}"]), float(replicate[f"insulin_time_{k}"])) for k in (1, 2) if float(replicate[f"insulin_dose_{k}"]) != 0.0]


def Brannmark_events(replicate, df_dict):
    return "\n".join(f"at (time >= {T_PREEQUIL + when!r}): {name} = {dose!r}" for name, dose, when in doses(replicate))
