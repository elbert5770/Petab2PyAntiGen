import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Metabolism.sphingolipid_Armistead_CellDeathDis2024 import observable_ids


def plot_results(paths, results_dict):
    """Model (lines) and data (dots, every replicate) of the four concentrations in the wild type and in the Hai1a mutant."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.2))
    colours = {"wild_type": "#2a78d6", "mutant": "#eb6834"}
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for ax, name in zip(axes, observable_ids()):
            ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color=colours.get(label, "k"), lw=1.2, label=label)
            ax.plot(data["time"], data[name], "o", color=colours.get(label, "k"), ms=3, alpha=0.7)
    for ax, name in zip(axes, observable_ids()):
        ax.set_title(name)
        ax.set_xlabel("time (days)")
    axes[0].legend(fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
