import os

import matplotlib.pyplot as plt
import numpy as np


def plot_results(paths, results_dict):
    """Model against measurement for every point, one panel per kind: the 12 gene expressions (log10), the receptor, and the SMAD percentages and counts
    (the same point is drawn once per replicate)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    kinds = {"gene (log10)": [], "SMAD fractions (%)": [], "TGFbR and SMAD counts": []}
    for label, item in results_dict.items():
        results, data = item["results"], item["data"][label]
        for obs in [c for c in data.columns if c != "time"]:
            d = data[data[obs].notna()]
            model = np.interp(d["time"], results["time"], results[obs])
            kind = "gene (log10)" if obs.endswith("_gene_expression_OE_nExpID100") else "SMAD fractions (%)" if "IP_" in obs and "molecules_per_cell" not in obs else "TGFbR and SMAD counts"
            kinds[kind].extend(zip(d[obs], model))
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), squeeze=False)
    for ax, (kind, points) in zip(axes[0], kinds.items()):
        xy = np.array(points).reshape(-1, 2)
        if len(xy):
            ax.scatter(xy[:, 0], xy[:, 1], s=8, color="k")
            lim = [min(xy.min(), 0), xy.max() * 1.05]
            ax.plot(lim, lim, color="tab:red", lw=1)
        ax.set_title(f"{kind} ({len(xy)} points)", fontsize=9)
        ax.set_xlabel("measurement", fontsize=8)
        ax.set_ylabel("model", fontsize=8)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else "") + "   (black: measurements, red: identity)")
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
