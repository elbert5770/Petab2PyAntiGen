import os

import matplotlib.pyplot as plt
import numpy as np

from .Data import load_conditions

OBSERVABLES = [("observable_pY1068_percent", "pY1068 (% of EGFR)"), ("observable_pY1173_percent", "pY1173 (% of EGFR)"),
               ("observable_phosR_per", "phosphorylated EGFR (%)")]


def plot_results(paths, results_dict):
    """Model (line) and data (dots, with their sigma) of the three observables: the 25 nM time course, and the dose response at 300 s."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    cond = load_conditions().set_index("condition")
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), squeeze=False)
    for col, (obs, title) in enumerate(OBSERVABLES):
        ax_t, ax_d = axes[0, col], axes[1, col]
        doses = []
        for label, item in results_dict.items():
            results, data = item["results"], item["data"][label]
            if obs not in data or data[obs].notna().sum() == 0:
                continue
            d = data[data[obs].notna()]
            sigma = d[f"sigma_{obs}"]
            if len(d) > 1:                                  # the time course
                ax_t.plot(results["time"], results[obs], "-", color="tab:red", lw=1.3)
                ax_t.errorbar(d["time"], d[obs], yerr=sigma, fmt="o", color="k", ms=4, capsize=2)
            else:
                doses.append((cond.loc[label, "EGFconc"], float(np.interp(d["time"].iloc[0], results["time"], results[obs])),
                              float(d[obs].iloc[0]), float(sigma.iloc[0])))
        for conc, model, y, sg in sorted(doses):
            ax_d.plot(conc, model, "o", color="tab:red", mfc="none", ms=7)
            ax_d.errorbar(conc, y, yerr=sg, fmt="o", color="k", ms=4, capsize=2)
        ax_d.set_xscale("log")
        ax_d.set_xlabel("EGF (M)", fontsize=8)
        ax_t.set_xlabel("time (s)", fontsize=8)
        ax_t.set_title(title + ": 25 nM EGF", fontsize=9)
        ax_d.set_title(title + ": dose response at 300 s", fontsize=9)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (red: model, black: data +- sigma)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
