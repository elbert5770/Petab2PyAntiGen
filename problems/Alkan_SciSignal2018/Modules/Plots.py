import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from antimony_modules.Oncology.dna_damage_response_Alkan_SciSignal2018 import observable_ids
from AntiGen_paths import REPO_ROOT

DRUG = {"Dox_level": "#eb6834", "Gem_level": "#2a78d6", "SN38_level": "#2a9d5c"}


def _colour(levels):
    """The drug of a condition (doxorubicin, gemcitabine or SN-38; grey for the untreated one)."""
    for column, colour in DRUG.items():
        if levels.get(column, 0) > 0:
            return colour
    return "#888888"


def plot_results(paths, results_dict):
    """Model (lines) and data (dots, every replicate) of the twelve observables in every condition that has data for them, coloured by drug."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    levels = pd.read_csv(os.path.join(REPO_ROOT, "data", "Alkan_SciSignal2018_conditions.csv")).set_index("condition").to_dict("index")
    fig, axes = plt.subplots(3, 4, figsize=(15, 9))
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        colour = _colour(levels.get(label, {}))
        for ax, name in zip(axes.ravel(), observable_ids()):
            if not data[name].notna().any():
                continue
            ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color=colour, lw=0.8, alpha=0.7)
            ax.plot(data["time"], data[name], "o", color=colour, ms=2, alpha=0.5)
    for ax, name in zip(axes.ravel(), observable_ids()):
        ax.set_title(name, fontsize=9)
        ax.set_xlabel("time (h)", fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "  (orange: doxorubicin, blue: gemcitabine, green: SN-38)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
