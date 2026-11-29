import os

import matplotlib.pyplot as plt
import numpy as np

from antimony_modules.Signaling.camp_pka_Isensee_JCB2018 import observable_ids


def plot_results(paths, results_dict):
    """Model against data for every measurement, one panel per observable (each has its own scale, so the comparison is model value against measured value, with the
    identity line)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    points = {o: [] for o in observable_ids()}
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for obs in [c for c in data.columns if c in points and data[c].notna().any()]:
            d = data[data[obs].notna()]
            model = np.interp(d["time"], results["time"], results[obs])
            points[obs].extend(zip(d[obs], model))
    fig, axes = plt.subplots(1, len(points), figsize=(2.8 * len(points), 3.2), squeeze=False)
    for ax, (obs, xy) in zip(axes[0], points.items()):
        xy = np.array(xy).reshape(-1, 2)
        if len(xy):
            lim = [min(xy.min(), xy.max()) * 0.9, xy.max() * 1.1]
            ax.scatter(xy[:, 0], xy[:, 1], s=8, color="k")
            ax.plot(lim, lim, color="tab:red", lw=1)
        ax.set_title(f"{obs.replace('_JI09_', chr(10) + 'JI09_')} ({len(xy)})", fontsize=6)
        ax.set_xlabel("data", fontsize=7)
        ax.set_ylabel("model", fontsize=7)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (black: measurements, red: identity)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
