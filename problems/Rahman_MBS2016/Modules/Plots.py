import os

import matplotlib.pyplot as plt


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the yearly prevalence."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, ax = plt.subplots(figsize=(6, 4))
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        ax.plot(results["time"], results["observable_prevalence"], "-", color="tab:red", lw=1.4, label="model")
        ax.scatter(data["time"], data["observable_prevalence"], color="k", s=14, zorder=5, label="data")
    ax.set_xlabel("time (years)")
    ax.set_ylabel("prevalence (% of the population)")
    ax.legend()
    tag = paths.get("plot_tag")
    ax.set_title(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
