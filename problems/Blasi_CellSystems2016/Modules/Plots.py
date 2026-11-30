import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Histone.h4_acetylation_Blasi_CellSystems2016 import MEASURED, observable_ids


def plot_results(paths, results_dict):
    """The steady-state fraction of each H4 state (log scale): the model (bars) and the replicate measurements (dots), one position per state."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, ax = plt.subplots(figsize=(10, 3.8))
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for i, name in enumerate(observable_ids()):
            ax.plot([i], [np.exp(np.asarray(results[name])[-1])], "_", color="tab:red", ms=18, mew=2.5, label="model" if i == 0 else None)
            ok = data[name].dropna()
            ax.plot([i] * len(ok), np.exp(ok), "ko", ms=3, label="data (replicates)" if i == 0 else None)
    ax.set_yscale("log")
    ax.set_xticks(range(len(MEASURED)))
    ax.set_xticklabels(MEASURED, rotation=60, ha="right", fontsize=8)
    ax.set_ylabel("fraction of H4")
    ax.legend()
    tag = paths.get("plot_tag")
    ax.set_title(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
