import os

import matplotlib.pyplot as plt
import numpy as np


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the observable Ca, both on PEtab's log10 scale."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, ax = plt.subplots(figsize=(8, 3.8))
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        ax.plot(np.asarray(results["time"]), np.asarray(results["Ca"]), "-", color="tab:red", lw=1.3, label="model")
        ax.plot(data["time"], data["Ca"], "ko", ms=3, label="data")
    ax.set_xlabel("time")
    ax.set_ylabel("log10(offset + Z * scale)")
    ax.legend()
    tag = paths.get("plot_tag")
    ax.set_title(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
