import os

import matplotlib.pyplot as plt

from antimony_modules.Signaling.erbb_network_Chen_MSB2009 import OBSERVABLES


def plot_results(paths, results_dict):
    """Model (line) and data with their sigma (dots) of the three observables, one row per condition; the ligand acts from t = 1800 s."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    names = list(OBSERVABLES)
    fig, axes = plt.subplots(len(results_dict), len(names), figsize=(11, 2.6 * len(results_dict)), sharex=True, squeeze=False)
    for row, (label, item) in zip(axes, results_dict.items()):
        results, data = item["results"], item["data"][label]
        for ax, name in zip(row, names):
            ax.plot(results["time"], results[name], "-", color="tab:red", lw=1.4)
            ax.errorbar(data["time"], data[name], yerr=data[f"sigma_{name}"], fmt="ko", ms=3, capsize=2)
            ax.set_title(f"{label}: {name}", fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("time (s)")
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
