"""Render publication figures from the sealed offline V04-O diagnostic products."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from ssta_model.analysis.vertical_exchange_adequacy import OUT, read


def plot(out):
    target = out / "figures"
    target.mkdir(exist_ok=False)
    m = read(out / "comparison_metrics.json")
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 6), layout="constrained")
    names = ["CNES_surface", "CNES_layer", "DUACS_surface", "DUACS_layer"]
    labels = ["CNES surface", "CNES + shear", "DUACS surface", "DUACS + shear"]
    x = np.arange(len(names))
    for j, (key, title) in enumerate(
        [
            ("up_Sv", "Positive part of mean divergence"),
            ("mean_monthly_up_Sv", "Mean positive monthly divergence"),
        ]
    ):
        axes[0].bar(
            x + (j - 0.5) * 0.34,
            [m["regional"]["all"][k][key] for k in names],
            0.33,
            label=title,
            color=["#2a5875", "#c06a39"][j],
        )
    axes[0].set(
        xticks=x,
        xticklabels=labels,
        ylabel="Upward transport (Sv)",
        title="Regional common four-face support",
    )
    axes[0].legend(frameon=False, loc="upper left")
    groups = ["all", "deep", "deep_rapid_7d", "E3_high_current_majority"]
    for j, (key, title) in enumerate(
        [
            ("zero", "Zero incoming anomaly"),
            ("observed_base", "Observed incoming anomaly"),
        ]
    ):
        values = [
            m["fixed_E3_footprint"][k][key]["upward_transport"][
                "layer_covariance_K2_day"
            ]
            if k in m["fixed_E3_footprint"]
            else np.nan
            for k in groups
        ]
        axes[1].bar(
            x + (j - 0.5) * 0.34,
            values,
            0.33,
            label=title,
            color=["#2a5875", "#3b8873"][j],
        )
    axes[1].set(
        xticks=x,
        xticklabels=["All", "Deep", "Deep, τ < 7 d", "High-current majority"],
        ylabel="Layer–exchange covariance (K²/day)",
        title="E3 footprint proxy • upward-transport weights",
    )
    axes[1].legend(frameon=False)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.20)
    for ext in ("pdf", "png"):
        fig.savefig(target / f"rates_and_thermal_exchange.{ext}", dpi=230)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.8), layout="constrained")
    with xr.open_dataset(out / "coeval_exchange.nc") as d:
        for i, label in enumerate(["CNES_surface", "DUACS_layer"]):
            tau = 86400 * d["lambda"].sel(variant=label).values
            use = d.four_face_support.values.astype(bool)
            marks = axes[i].scatter(
                d.longitude.values[use],
                d.latitude.values[use],
                c=tau[use],
                s=21,
                vmin=0,
                vmax=0.25,
                cmap="viridis",
                edgecolors="none",
            )
            axes[i].set(
                xlabel="Longitude (°)",
                ylabel="Latitude (°)",
                title=labels[0 if i == 0 else 3],
                xlim=(-80, -40),
                ylim=(30, 50),
            )
        fig.colorbar(marks, ax=axes, label="Relaxation rate (day⁻¹)", extend="max")
    for ext in ("pdf", "png"):
        fig.savefig(target / f"regional_relaxation.{ext}", dpi=230)
    plt.close(fig)


if __name__ == "__main__":
    plot(Path.cwd() / OUT)
