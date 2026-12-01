import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Signaling.jak_stat5_cis_socs3_Bachmann_MSB2011 import observable_ids


def plot_results(paths, results_dict):
    """Model (lines) and data (dots) of the readout series: one panel per PEtab observable, one colour per condition."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    groups = {}
    for name in observable_ids():
        key = name.replace("observable_", "")
        for suffix in ("_long", "_socs3oe", "_shp1oe", "_actd", "_cisoe_pepor", "_cisoe", "_dr7", "_dr30", "_dr90", "_dr10", "_fine"):
            if key.endswith(suffix):
                key = key[:-len(suffix)]
                break
        groups.setdefault(key, []).append(name)
    ncols = 5
    nrows = -(-len(groups) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 2.6 * nrows), squeeze=False)
    colours = plt.cm.tab20.colors
    for ax, (key, names) in zip(axes.ravel(), groups.items()):
        for i, (label, item) in enumerate(results_dict.items()):
            results, data = item["results"], item["data"][label]
            for name in names:
                if name in data and data[name].notna().any():
                    ax.plot(np.asarray(results["time"]), np.asarray(results[name]), "-", color=colours[i % 20], lw=0.8)
                    ax.plot(data["time"], data[name], ".", color=colours[i % 20], ms=3)
        ax.set_title(key, fontsize=8)
        ax.tick_params(labelsize=6)
    for ax in axes.ravel()[len(groups):]:
        ax.axis("off")
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
