import os

import matplotlib.pyplot as plt

PANELS = [("cumulative_cases", "cumulative symptomatic cases"), ("cumulative_deaths", "cumulative deaths")]


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the cumulative cases and deaths, one panel each, on a log axis (the counts grow by a factor of 1000)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), squeeze=False)
    for ax, (obs, title) in zip(axes[0], PANELS):
        for label, item in results_dict.items():
            results, data = item["results"], item["data"][label]
            ax.plot(results["time"], results[obs], "-", color="tab:red", lw=1.4, label="model")
            d = data[data[obs] > 0]
            ax.scatter(d["time"], d[obs], color="k", s=12, zorder=5, label="data")
        ax.set_yscale("log")
        ax.set_xlabel("days from 2020-03-06")
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
