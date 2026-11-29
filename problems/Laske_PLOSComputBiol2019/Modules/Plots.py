import os

import matplotlib.pyplot as plt
import numpy as np

LOG_PANELS = [("RM5", "mRNA of segment 5 (ln)"), ("RVSegTot", "vRNA per segment (ln)"), ("RCSegTot", "cRNA per segment (ln)"), ("Vrel", "released virions (ln)")]


def plot_results(paths, results_dict):
    """Model (line) and data (dots) of the four log observables, and the nuclear fraction (the eight FracNucInt observables are one panel)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    fig, axes = plt.subplots(1, 5, figsize=(17, 3.6), squeeze=False)
    for ax, (obs, title) in zip(axes[0], LOG_PANELS):
        for label, item in results_dict.items():
            results, data = item["results"], item["data"][label]
            if obs not in data or data[obs].notna().sum() == 0:
                continue
            d = data[data[obs].notna()]
            ax.plot(results["time"], results[obs], "-", color="tab:red", lw=1.3)
            ax.scatter(d["time"], d[obs], color="k", s=12, zorder=5)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("time (h)", fontsize=8)
    ax = axes[0, 4]
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        cols = [c for c in data.columns if c.startswith("FracNucInt_")]
        if not cols:
            continue
        ax.plot(results["time"], results[cols[0]], "-", color="tab:red", lw=1.3)
        t = data["time"].to_numpy()
        y = np.array([data.loc[data[c].notna(), c].iloc[0] for c in cols])
        tt = np.array([data.loc[data[c].notna(), "time"].iloc[0] for c in cols])
        ax.scatter(tt, y, color="k", s=12, zorder=5)
    ax.set_title("nuclear fraction (%)", fontsize=9)
    ax.set_xlabel("time (h)", fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (line: model, dots: data)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
