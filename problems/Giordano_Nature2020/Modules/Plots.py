import os

import matplotlib.pyplot as plt

PANELS = [("observable_TotalCases", "total cases"), ("observable_CurrentCases", "current cases"), ("observable_Recovered", "recovered"), ("observable_Deaths", "deaths"),
          ("observable_DiagHome", "diagnosed, at home"), ("observable_Hospit", "hospitalised"), ("observable_ICU", "intensive care")]


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the seven observables, one panel each (fractions of the population)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(2, 4, figsize=(14, 6.4), squeeze=False)
    for ax, (obs, title) in zip(axes.ravel(), PANELS):
        for label, item in results_dict.items():
            results, data = item["results"], item["data"][label]
            ax.plot(results["time"], results[obs], "-", color="tab:red", lw=1.4, label="model")
            ax.scatter(data["time"], data[obs], color="k", s=10, zorder=5, label="data")
        ax.set_yscale("log")
        ax.set_xlabel("time (days)", fontsize=8)
        ax.set_title(title, fontsize=9)
    axes.ravel()[0].legend(fontsize=8)
    axes.ravel()[-1].axis("off")
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
