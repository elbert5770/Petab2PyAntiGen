import os

import matplotlib.pyplot as plt
import numpy as np

NAMES = {"u_CA": "California", "u_NY": "New York"}


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the confirmed infected in each state, one panel each, on a log scale."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, len(results_dict), figsize=(4.5 * len(results_dict), 3.6), squeeze=False)
    for ax, (label, item) in zip(axes[0], results_dict.items()):
        results, data = item["results"], item["data"][label]
        name = "y_I_" + label.split("_")[1]
        ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color="tab:red", lw=1.4, label="model")
        ax.plot(data["time"], data[name], "ko", ms=3, label="data")
        ax.set_yscale("log")
        ax.set_xlabel("day after 2020-03-20")
        ax.set_title(NAMES.get(label, label))
    axes[0, 0].legend()
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
