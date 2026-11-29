import os

import matplotlib.pyplot as plt

from antimony_modules.Signaling.raf_mek_erk_Fiedler_BMCSystBiol2016 import GELS


def plot_results(paths, results_dict):
    """Model (lines, one per gel: the gel's scale times the species) and data (dots) of phosphorylated ERK and MEK, one panel per condition and readout."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(2, len(results_dict), figsize=(4.2 * len(results_dict), 6), squeeze=False)
    colours = dict(zip(GELS, plt.cm.tab10.colors))
    for col, (label, item) in enumerate(results_dict.items()):
        results, data = item["results"], item["data"][label]
        for row, obs in enumerate(("pErk", "pMek")):
            ax = axes[row][col]
            for g in GELS:
                name = f"{obs}_{g}"
                ax.plot(results["time"] - results["time"][0], results[name], "-", color=colours[g], lw=1.2)
                if name in data.columns:
                    d = data[data[name].notna()]
                    ax.scatter(d["time"] - results["time"][0], d[name], color=colours[g], s=12, zorder=5, label=g)
            ax.set_title(f"{label}: {obs}", fontsize=9)
            ax.set_xlabel("time (h)", fontsize=8)
    axes[0][0].legend(fontsize=7)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
