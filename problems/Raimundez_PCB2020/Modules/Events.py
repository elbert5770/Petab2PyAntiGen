from .Solver_settings import T_PREEQUIL

# What each PEtab condition does after the pre-equilibration, which has every input off: PEtab says it with the levels EGF_level and CET_level and
# the SBML rules EGF := 0.161 * EGF_level * piecewise(0, time < 0, 1) (the condition's own clock starts at 0); here an input that is on is set by an
# event at the end of the pre-equilibration. 22 of the 170 conditions switch nothing on.


def generate_no_events(replicate, df_dict):
    return ''


def Raimundez_events(replicate, df_dict):
    return "\n".join(f"at (time >= {T_PREEQUIL!r}): {name} = {replicate[name]!r}" for name in ("EGF_level", "CET_level") if replicate[name])
