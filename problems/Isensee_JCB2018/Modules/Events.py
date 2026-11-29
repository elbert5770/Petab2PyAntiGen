from .Solver_settings import T_PREEQUIL

# What each PEtab condition does after the pre-equilibration, which has every input off: PEtab says it with a level and a time per input and the SBML rules
# Fsk := Fsk_level * piecewise(0, time - Fsk_time < 0, 1) (the condition's own clock starts at 0); here an input that is on is set by an event at
# T_PREEQUIL + its time. The columns are those of data/Isensee_JCB2018_conditions.csv; IBMX and H89 are on from the start (their times are 0).

INPUTS = {                      # model input: (level column, time column)
    "Fsk": ("Fsk_level", "Fsk_time"),
    "IBMXex": ("IBMX_level", "IBMX_time"),
    "H89": ("H89_level", "H89_time"),
    "Sp8_Br_cAMPS_AM": ("Sp8_Br_cAMPS_AM_level", "Sp8_Br_cAMPS_AM_time"),
    "Rp8_Br_cAMPS_pAB": ("Rp8_Br_cAMPS_pAB_level", "Rp8_Br_cAMPS_pAB_incubation_time"),
    "Rp8_pCPT_cAMPS_pAB": ("Rp8_pCPT_cAMPS_pAB_level", "Rp8_pCPT_cAMPS_pAB_incubation_time"),
    "Rp_cAMPS_pAB": ("Rp_cAMPS_pAB_level", "Rp_cAMPS_pAB_incubation_time"),
}


def switches(replicate):
    """The inputs this condition switches on."""
    return [name for name, (level, _) in INPUTS.items() if replicate[level]]


def generate_no_events(replicate, df_dict):
    return ""


def Isensee_events(replicate, df_dict):
    return "\n".join(f"at (time >= {T_PREEQUIL + replicate[when]!r}): {name} = {float(replicate[level])!r}"
                     for name, (level, when) in INPUTS.items() if replicate[level])
