import os

import matplotlib.pyplot as plt

from antimony_modules.Metabolism.carotenoid_cleavage_Bruno_JExpBot2016 import OBSERVABLES

NAMES = {"ob10": "beta-apo-10'-carotenal", "obcar": "beta-carotene", "obcry": "beta-cryptoxanthin", "oohb10": "3-OH-beta-apo-10'-carotenal", "ozea": "zeaxanthin"}


def plot_results(paths, results_dict):
    """Model (lines) and data (dots, with their sigma) of every condition, one panel each; one colour per observable (the substrate is the one that falls)."""
    plot_path, MODEL_NAME = paths["plot_path"], paths["MODEL_NAME"]
    n = len(results_dict)
    fig, axes = plt.subplots(2, (n + 1) // 2, figsize=(4 * ((n + 1) // 2), 6), squeeze=False)
    colours = dict(zip(OBSERVABLES, plt.cm.tab10.colors))
    for ax, (label, item) in zip(axes.ravel(), results_dict.items()):
        results, data = item["results"], item["data"][label]
        for obs in OBSERVABLES:
            if data[obs].notna().any():
                ax.plot(results["time"], results[obs], "-", color=colours[obs], lw=1.3, label=NAMES[obs])
                ok = data[obs].notna()
                ax.errorbar(data.loc[ok, "time"], data.loc[ok, obs], yerr=data.loc[ok, "sigma_" + obs], fmt="o", ms=3, color=colours[obs], lw=0.8)
        ax.set_title(label, fontsize=9)
        ax.set_xlabel("time (min)")
        ax.legend(fontsize=6)
    tag = paths.get("plot_tag")
    fig.suptitle(MODEL_NAME + (f" - {tag}" if tag else ""))
    fig.tight_layout()
    plot_name = os.path.join(plot_path, MODEL_NAME + (f"_{tag}" if tag else "") + ".png")
    fig.savefig(plot_name, bbox_inches="tight")
    print(f"Plot saved to: {plot_name}")
    plt.close(fig)
