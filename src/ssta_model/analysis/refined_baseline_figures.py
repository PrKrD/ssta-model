"""Six compact N03 figure families on the existing comparison geometry."""

import json

import numpy as np


def figures(out, ds, rows, series, monthly, textures, package):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(out / f"{name}.{ext}", bbox_inches="tight")
        plt.close(fig)

    def map_panel(ax, values, title, limit):
        im = ax.scatter(
            ds.longitude,
            ds.latitude,
            c=values,
            s=1.2,
            marker="s",
            cmap="viridis",
            vmin=0,
            vmax=limit,
            rasterized=True,
        )
        ax.set(
            xlim=(-180, 180),
            ylim=(-85, 85),
            title=title,
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#e6e6e6")
        return im

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
    for ax, key, title in zip(
        axes,
        ["rms_error_K", "weighted_correlation", "temporal_std_rms_amplitude_ratio"],
        ["ERA5 RMSE (K)", "Weighted correlation", "Local temporal amplitude ratio"],
    ):
        for j, season in enumerate(["all", "winter"]):
            ax.bar(
                np.arange(2) + (j - 0.5) * 0.35,
                [
                    next(
                        r[key]
                        for r in rows
                        if r["experiment"] == e
                        and r["region"] == "Global"
                        and r["season"] == season
                    )
                    for e in ["original", "n03"]
                ],
                width=0.35,
                label=season,
            )
        ax.set(xticks=[0, 1], xticklabels=["Original", "N03"], title=title)
        ax.legend()
    save(fig, "01_comparison_metrics")
    fig, ax = plt.subplots(figsize=(11, 4), layout="constrained")
    v = ds.trajectory_rms_difference.values
    limit = float(np.nanpercentile(v, 99))
    im = map_panel(
        ax, v, "N03 − original: temporal RMS over 60 integrated months", limit
    )
    fig.colorbar(im, ax=ax, label="K", extend="max")
    save(fig, "02_trajectory_spatial_rms")
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    limit = max(
        float(np.nanpercentile(ds[f"{e}_{s}_temporal_std"], 99))
        for e in ["original", "n03", "ERA5"]
        for s in ["all", "winter"]
    )
    for r, season in enumerate(["all", "winter"]):
        for c, e in enumerate(["original", "n03", "ERA5"]):
            im = map_panel(
                axes[r, c],
                ds[f"{e}_{season}_temporal_std"],
                f"{e} · {season} · local temporal std",
                limit,
            )
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="K · population std; initialization excluded",
        extend="max",
    )
    save(fig, "03_temporal_variability")
    fig, axes = plt.subplots(2, 2, figsize=(13, 6), layout="constrained")
    dates = ds.time.values[1:]
    for ax, name in zip(
        axes.flat, [k for k in series if k not in ["Global", "North", "South"]]
    ):
        for label, record in series[name].items():
            ax.plot(dates, record["mean_K"], label=label)
        ax.set(title=name, ylabel="Area mean anomaly (K)")
        ax.legend()
        ax.grid(alpha=0.2)
    save(fig, "04_regional_series")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    for ax, key in zip(axes, ["rms_K", "maximum_K"]):
        for h in ["north", "south"]:
            for scope, style in [
                ("full_active", "-"),
                ("interior", "--"),
                ("boundary_influenced", ":"),
            ]:
                selected = [
                    v[key]
                    for v in monthly
                    if v["hemisphere"] == h and v["scope"] == scope
                ]
                ax.plot(dates, selected, style, label=h + " " + scope)
        ax.set(title="N03 − original · " + key, ylabel="K")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.2)
    save(fig, "05_difference_evolution")
    fig, axes = plt.subplots(2, 3, figsize=(15, 7), layout="constrained")
    for r, h in enumerate(["north", "south"]):
        for label in ["original", "n03"]:
            records = [
                v for v in textures if v["experiment"] == label and v["hemisphere"] == h
            ]
            axes[r, 0].plot(
                dates,
                [v["neighbour_contrast_rms_K"] for v in records],
                label=label + " contrast",
            )
            axes[r, 1].plot(
                dates, [v["minimum_K"] for v in records], label=label + " min"
            )
            axes[r, 1].plot(
                dates, [v["maximum_K"] for v in records], label=label + " max"
            )
        stages = json.loads((package / f"model_{h}_mode_monitor.json").read_text())
        axes[r, 2].plot([v["high_mode_projection_K"] for v in stages], linewidth=0.7)
        axes[r, 0].set(title=h + " · neighbour contrast RMS", ylabel="K")
        axes[r, 1].set(title=h + " · monthly anomaly extremes", ylabel="K")
        axes[r, 2].set(
            title=h + " · approximate stiff-mode projection",
            xlabel="Implicit stage",
            ylabel="K",
        )
        for ax in axes[r]:
            ax.grid(alpha=0.2)
        axes[r, 0].legend()
        axes[r, 1].legend(fontsize=7)
    save(fig, "06_stiffness_texture_extremes")
    gradient_companion(out)


def gradient_companion(out):
    """Actual spherical-gradient panel within the sixth diagnostic family."""
    import csv

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = list(csv.DictReader((out / "texture_and_extremes.csv").open()))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), layout="constrained")
    for ax, h in zip(axes, ["north", "south"]):
        for label in ["original", "n03"]:
            records = [
                v for v in rows if v["hemisphere"] == h and v["experiment"] == label
            ]
            ax.plot(
                np.array([v["month"] for v in records], dtype="datetime64[M]"),
                [float(v["gradient_rms_K_100km"]) for v in records],
                label=label,
            )
        ax.set(title=h + " · strict spherical-gradient RMS", ylabel="K per 100 km")
        ax.grid(alpha=0.2)
        ax.legend()
    for ext in ["png", "pdf"]:
        path = out / f"06b_gradient_rms.{ext}"
        if path.exists():
            raise FileExistsError("Existing gradient figure preserved")
        fig.savefig(path, bbox_inches="tight", dpi=220)
    plt.close(fig)
