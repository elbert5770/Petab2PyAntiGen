import os

import matplotlib.pyplot as plt

PANELS = [("pEGFR_tot", "pEGFR"), ("pAkt_tot", "pAkt"), ("pS6_tot", "pS6")]


def plot_results(paths, results_dict):
    """Model (lines) and data (dots, with their sigma) of the three observables, one panel each, one colour per EGF concentration."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), squeeze=False)
    colours = plt.cm.viridis([i / max(len(results_dict) - 1, 1) for i in range(len(results_dict))])
    for ax, (obs, title) in zip(axes[0], PANELS):
        for colour, (label, item) in zip(colours, results_dict.items()):
            results, data = item["results"], item["data"][label]
            ax.plot(results["time"], results[obs], "-", color=colour, lw=1.3)
            ax.errorbar(data["time"], data[obs], yerr=data["sigma_" + obs], fmt="o", ms=3, color=colour, lw=0.8)
        ax.set_xlabel("time (s)")
        ax.set_title(title, fontsize=10)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (colour: EGF 0.1 ... 30 ng/mL)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
