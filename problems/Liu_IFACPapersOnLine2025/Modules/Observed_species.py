def observed_tumor(r):
    """The result columns: time, PEtab's observable and its sigma (AMICI differentiates only those)."""
    return ["time", "tumor_num", "sigma_tumor_num"]
