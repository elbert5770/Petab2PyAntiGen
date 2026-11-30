import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Signaling.insulin_receptor_Brannmark_JBC2010 import OBSERVABLES
from .Data import load_conditions
from .Solver_settings import T_PREEQUIL


def plot_results(paths, results_dict):
    """Model (lines) and data (dots) of the time courses (100 nM and the two steps) and, as a dose response, the value at 10 minutes of every dose."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    dose_of = dict(zip(load_conditions()["condition"], load_conditions()["insulin_dose_1"]))
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    colours = dict(zip(OBSERVABLES, plt.cm.tab10.colors))
    dose_response = []
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        t = np.asarray(results["time"]) - T_PREEQUIL                      # the condition's own clock
        for obs, ax in (("IR1_P_1Step", axes[0]), ("IRS1_P_1Step", axes[0]), ("IRS1_P_2Step", axes[1])):
            if obs in data and data[obs].notna().any():                   # the loader drops the series a condition does not measure
                ok = data[obs].notna()
                ax.plot(t, np.asarray(results[obs]), "-", color=colours[obs], lw=1.3, label=obs)
                ax.plot(data.loc[ok, "time"] - T_PREEQUIL, data.loc[ok, obs], "o", ms=3, color=colours[obs])
        ok = data["IRS1_P_DosR"].notna() if "IRS1_P_DosR" in data else data["time"] < 0
        if ok.any():                                                    # the dose response: the value at the measured time (10 minutes)
            t10 = data.loc[ok, "time"].iloc[0]
            model = float(np.asarray(results["IRS1_P_DosR"])[np.abs(np.asarray(results["time"]) - t10).argmin()])
            dose_response.append((dose_of[label], model, float(data.loc[ok, "IRS1_P_DosR"].iloc[0])))
    for dose, model, value in sorted(dose_response):
        axes[2].plot(max(dose, 3e-3), model, "s", color="tab:red", ms=4)
        axes[2].plot(max(dose, 3e-3), value, "o", color="k", ms=4)
    axes[2].set_xscale("log")
    axes[0].set_title("100 nM insulin")
    axes[1].set_title("two insulin steps")
    axes[2].set_title("dose response at 10 min (squares: model; 0 nM at 3e-3)")
    for ax in axes[:2]:
        ax.set_xlabel("time (min)")
        ax.legend(fontsize=7)
    axes[2].set_xlabel("insulin (nM)")
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
