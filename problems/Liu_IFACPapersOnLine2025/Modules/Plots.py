import os

import matplotlib.pyplot as plt


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the tumour's cells in the two conditions."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, ax = plt.subplots(figsize=(6, 4))
    colors = {"vvDD": "tab:red", "ctrl": "tab:blue"}
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        ax.plot(results["time"], results["tumor_num"], "-", color=colors.get(label, "k"), lw=1.4, label=f"{label} (model)")
        ax.scatter(data["time"], data["tumor_num"], color=colors.get(label, "k"), s=12, zorder=5, label=f"{label} (data)")
    ax.set_xlabel("time")
    ax.set_ylabel("tumour cells")
    ax.legend(fontsize=8)
    tag = paths.get("plot_tag")
    ax.set_title(MODEL_NAME + (f" - {tag}" if tag else ""), fontsize=10)
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
