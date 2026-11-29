import os

import matplotlib.pyplot as plt
import numpy as np


def plot_results(paths, results_dict):
    """Model against measurement of every simulated condition (the relative proliferation at steady state), with the identity line."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    xy = []
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        col = [c for c in data.columns if c.startswith("proliferation_")][0]
        xy.append((float(data[col].iloc[0]), float(results[col][-1])))
    xy = np.array(xy)
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    ax.scatter(xy[:, 0], xy[:, 1], s=6, color="k")
    lim = [0, max(xy.max(), 1.2)]
    ax.plot(lim, lim, color="tab:red", lw=1)
    ax.set_xlabel("measured relative proliferation")
    ax.set_ylabel("model")
    tag = paths.get("plot_tag")
    ax.set_title(f"{MODEL_NAME} ({len(xy)} conditions)" + (f" - {tag}" if tag else ""), fontsize=9)
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
