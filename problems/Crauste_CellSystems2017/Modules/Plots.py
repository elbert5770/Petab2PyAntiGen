import os

import matplotlib.pyplot as plt

from antimony_modules.Immunology.t_cell_response_Crauste_CellSystems2017 import observable_ids


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the four cell types, one panel each (counts on a log axis: they span four decades)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    names = observable_ids()
    fig, axes = plt.subplots(2, 2, figsize=(8, 6), sharex=True)
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for ax, name in zip(axes.ravel(), names):
            ax.plot(results["time"], results[name], "-", color="tab:red", lw=1.4, label="model")
            ok = data[name].notna()
            ax.errorbar(data.loc[ok, "time"], data.loc[ok, name], yerr=data.loc[ok, f"sigma_{name}"], fmt="ko", ms=3, capsize=2, label="data")
            ax.set_yscale("log")
            ax.set_title(name.replace("observable_", ""))
    for ax in axes[1]:
        ax.set_xlabel("day")
    axes[0, 0].legend()
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
