def observed_for(columns):
    """The result columns of one replicate: time, the observables it has data for and the sigma of each (AMICI differentiates only these)."""
    columns = list(columns)
    wanted = ["time"] + columns + [f"sigma_{c}" for c in columns]

    def observed(r):
        return wanted

    return observed
