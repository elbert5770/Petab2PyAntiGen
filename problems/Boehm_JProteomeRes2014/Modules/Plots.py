import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Signaling.jak_stat5_Boehm_JProteomeRes2014 import observable_ids

TITLES = {"pSTAT5A_rel": "phosphorylated STAT5A (%)", "pSTAT5B_rel": "phosphorylated STAT5B (%)", "rSTAT5A_rel": "total STAT5A (%)"}


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the three observables, one panel each."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for ax, name in zip(axes, observable_ids()):
            ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color="tab:red", lw=1.4, label="model")
            ax.plot(data["time"], data[name], "ko", ms=3, label="data")
            ax.set_title(TITLES[name], fontsize=10)
            ax.set_xlabel("time (min)")
    axes[0].legend()
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
