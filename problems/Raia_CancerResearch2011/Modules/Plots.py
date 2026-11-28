import os

import matplotlib.pyplot as plt
import numpy as np

from .Data import load_conditions
from antimony_modules.Signaling.il13_jak2_stat5_Raia_CancerResearch2011 import observable_ids


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of every observable, one panel each, a colour per IL-13 dose."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    dose = load_conditions().set_index("condition")["il13_level"]
    obs_ids = observable_ids()
    fig, axes = plt.subplots(2, 4, figsize=(15, 6.5), squeeze=False)
    colors = dict(zip(sorted(dose.unique()), plt.cm.viridis(np.linspace(0, 0.9, dose.nunique()))))
    for ax, obs in zip(axes.flat, obs_ids):
        for label, item in results_dict.items():
            results, data = item["results"], item["data"][label]
            if obs not in data or data[obs].notna().sum() == 0:
                continue
            d = data[data[obs].notna()]
            color = colors[dose[label]]
            ax.plot(results["time"], results[obs], "-", color=color, lw=1.2, label=f"IL-13 {dose[label]:g}")
            ax.scatter(d["time"], d[obs], color=color, s=12, zorder=5)
        ax.set_title(obs.replace("observable_", ""), fontsize=9)
        ax.set_xlabel("time (min)", fontsize=7)
        ax.legend(fontsize=6)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (line: model, dots: data)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
