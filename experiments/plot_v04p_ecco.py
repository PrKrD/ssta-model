"""Plot the retained regional native budget and staircase sensitivity."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from ssta_model.analysis.ecco_fixed_layer import OUT

if __name__ == "__main__":
    folder = Path(OUT)
    result = json.loads((folder / "numerical_result.json").read_text())
    fig, ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
    labels = [
        "Storage",
        "Horizontal\nadvection",
        "Vertical\nadvection",
        "Lateral\ndiffusion",
        "Explicit vertical\ndiffusion",
        "Implicit vertical\ndiffusion",
        "Surface excl.\nshortwave",
        "Absorbed\nshortwave",
    ]
    x = np.arange(len(labels))
    for j, (key, label, color) in enumerate(
        [
            ("shallow_staircase", "Shallow faces", "#5482a4"),
            ("fractional_reference", "Fractional cut", "#206451"),
            ("deep_staircase", "Deep faces", "#d48345"),
        ]
    ):
        v = list(result[key]["terms_W_m2"].values())
        ax.bar(x + (j - 1) * 0.25, v, 0.24, label=label, color=color)
    ax.set(
        xticks=x,
        xticklabels=labels,
        ylabel="Regional mean (W m⁻²)",
        title="ECCO fixed winter layer · February 2008 · 195 native cells",
    )
    ax.axhline(0, color="#434343", lw=0.7)
    ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.08))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(folder / "budget_sensitivity.png", dpi=220)
    fig.savefig(folder / "budget_sensitivity.pdf")
