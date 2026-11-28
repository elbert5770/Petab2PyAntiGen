import os

import matplotlib.pyplot as plt
import numpy as np

SIGNALS = ("EGFR", "MMET", "pEGFR", "pMAPK", "pAKT")


def plot_results(paths, results_dict):
    """Model against data for every measurement, one panel per signal (the 79 datasets are scaled blots, so the comparison is model value against
    measured value on log axes, with the identity line)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    points = {s: [] for s in SIGNALS}
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for obs in [c for c in data.columns if c not in ("time",) and not c.startswith("sigma_") and data[c].notna().any()]:
            d = data[data[obs].notna()]
            model = np.interp(d["time"], results["time"], results[obs])
            points[obs.split("_")[0]].extend(zip(d[obs], model))
    fig, axes = plt.subplots(1, len(SIGNALS), figsize=(3.2 * len(SIGNALS), 3.6), squeeze=False)
    for ax, signal in zip(axes[0], SIGNALS):
        xy = np.array(points[signal]).reshape(-1, 2)
        if len(xy):
            ax.scatter(np.maximum(xy[:, 0], 1e-4), np.maximum(xy[:, 1], 1e-4), s=10, color="k")
            lim = [max(1e-4, xy.min()), xy.max() * 1.3]
            ax.plot(lim, lim, color="tab:red", lw=1)
            ax.set_xscale("log")
            ax.set_yscale("log")
        ax.set_title(f"{signal} ({len(xy)} points)", fontsize=9)
        ax.set_xlabel("data", fontsize=8)
        ax.set_ylabel("model", fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (black: measurements, red: identity)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
