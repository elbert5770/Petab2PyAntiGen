import os

import matplotlib.pyplot as plt

from .Observed_species import OBSERVABLES


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the 16 observables: eight proteins, nucleus above, cytoplasm below (time in hours)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(2, 8, figsize=(22, 6), squeeze=False, sharex=True)
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for ax, name in zip(axes.flat, OBSERVABLES):
            ax.scatter(data["time"] / 3600, data[name], color="k", s=3, alpha=0.4)
            ax.plot(results["time"] / 3600, results[name], "-", color="tab:red", lw=1.2)
            ax.set_title(name.replace("obs_", "").replace("_median", ""), fontsize=8)
    for ax in axes[1]:
        ax.set_xlabel("time (h)", fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (line: model, dots: data)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
