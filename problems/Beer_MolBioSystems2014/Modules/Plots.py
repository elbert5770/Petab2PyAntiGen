import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.GeneRegulation.bacterial_induction_Beer_MolBioSystems2014 import observable_ids


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the culture and of the reporter in every condition: one panel per observable, one colour per strain (the experiments of a strain overlay)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    strains = ["wt", "T1", "T3", "T5"]
    colours = dict(zip(strains, plt.cm.tab10.colors))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    for label, item in results_dict.items():
        strain = label.split("_")[0].replace("typeID", "")
        results, data = item["results"], item["data"][label]
        for ax, name in zip(axes, observable_ids()):
            ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color=colours[strain], lw=1.0)
            ax.plot(data["time"], data[name], ".", color=colours[strain], ms=1.5, alpha=0.5)
    for ax, name in zip(axes, observable_ids()):
        ax.set_title(name)
        ax.set_xlabel("time (min)")
    axes[0].legend([plt.Line2D([], [], color=colours[s], lw=2) for s in strains], strains, fontsize=8, title="strain")
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
