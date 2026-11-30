"""Scientific S01 figures on one shared equirectangular projection."""

import numpy as np


def figures(datasets, monthly, relationships, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "savefig.dpi": 240})

    def save(fig, name):
        fig.savefig(output / f"{name}.png", bbox_inches="tight")
        fig.savefig(output / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    def map_panel(
        ax, arrays, title, *, limit=None, ratio=False, positive=False, interior=True
    ):
        population = np.concatenate([a[np.isfinite(a)] for a in arrays])
        if limit is None:
            limit = np.percentile(abs(population), 99) if len(population) else 1
        limit = max(float(limit), 1e-30)
        norm = LogNorm(vmin=1 / 64, vmax=64) if ratio else None
        for ds, values in zip(datasets, arrays):
            field = np.full(ds.supported.shape, np.nan)
            field.ravel()[ds.native_index.values] = (
                np.where(ds.interior.values, values, np.nan) if interior else values
            )
            lon = (ds.grid_longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            artist = ax.pcolormesh(
                lon[order],
                ds.grid_latitude.values,
                field[:, order],
                shading="nearest",
                rasterized=True,
                cmap="RdBu_r" if ratio or not positive else "viridis",
                norm=norm,
                vmin=None if ratio else 0 if positive else -limit,
                vmax=None if ratio else limit,
            )
        ax.set(
            xlim=(-180, 180),
            ylim=(-85, 85),
            title=title,
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#e6e6e6")
        ax.grid(alpha=0.2)
        return artist

    # Shared scale per directly comparable model/historical pair; extremes clipped
    # only for plotting with explicit colourbar extensions. Data retain all values.
    for process in ["advection", "obduction"]:
        fig, axes = plt.subplots(2, 4, figsize=(17, 6), layout="constrained")
        for r, season in enumerate(["all", "winter"]):
            for c, stat in enumerate(["mean", "rms"]):
                arrays = [
                    [
                        ds[f"{season}_{process}_{kind}_{stat}"].values * 86400
                        for ds in datasets
                    ]
                    for kind in ["model", "historical"]
                ]
                limit = np.percentile(
                    np.abs(
                        np.concatenate(
                            [
                                ds[f"{s}_{process}_{kind}_{stat}"].values[
                                    np.isfinite(
                                        ds[f"{s}_{process}_{kind}_{stat}"].values
                                    )
                                ]
                                * 86400
                                for s in ["all", "winter"]
                                for kind in ["model", "historical"]
                                for ds in datasets
                            ]
                        )
                    ),
                    99,
                )
                for k, kind in enumerate(["model", "historical"]):
                    ax = axes[r, c * 2 + k]
                    artist = map_panel(
                        ax,
                        arrays[k],
                        f"{season}: {kind} {stat}",
                        limit=limit,
                        positive=stat == "rms",
                    )
                    fig.colorbar(
                        artist,
                        ax=ax,
                        label="K/day",
                        extend="max" if stat == "rms" else "both",
                        shrink=0.75,
                    )
        fig.suptitle(
            f"Instantaneous {process}: reconstruction-safe interior; hemisphere winter DJF/JJA"
        )
        save(fig, f"01_{process}_comparison")
    for process in ["advection", "obduction", "combined"]:
        fig, axes = plt.subplots(2, 3, figsize=(13, 6), layout="constrained")
        shared_limits = []
        for stat in ["mean", "difference_rms"]:
            population = []
            for ds in datasets:
                for season in ["all", "winter"]:
                    values = (
                        ds[f"{season}_{process}_historical_mean"].values
                        - ds[f"{season}_{process}_model_mean"].values
                        if stat == "mean"
                        else ds[f"{season}_{process}_{stat}"].values
                    )
                    population.append(
                        abs(values[ds.interior.values.astype(bool)]) * 86400
                    )
            shared_limits.append(np.nanpercentile(np.concatenate(population), 99))
        for r, season in enumerate(["all", "winter"]):
            arrays = [
                ds[f"{season}_{process}_historical_mean"].values
                - ds[f"{season}_{process}_model_mean"].values
                for ds in datasets
            ]
            for c, (stat, values, ratio, positive) in enumerate(
                [
                    (
                        "historical − model signed mean",
                        [a * 86400 for a in arrays],
                        False,
                        False,
                    ),
                    (
                        "RMS difference",
                        [
                            ds[f"{season}_{process}_difference_rms"].values * 86400
                            for ds in datasets
                        ],
                        False,
                        True,
                    ),
                    (
                        "temporal correlation",
                        [
                            ds[f"{season}_{process}_correlation"].values
                            for ds in datasets
                        ],
                        False,
                        False,
                    ),
                ]
            ):
                artist = map_panel(
                    axes[r, c],
                    values,
                    f"{season}: {stat}",
                    limit=1 if c == 2 else shared_limits[c],
                    ratio=ratio,
                    positive=positive,
                )
                fig.colorbar(
                    artist,
                    ax=axes[r, c],
                    label="correlation" if c == 2 else "K/day",
                    extend="both",
                    shrink=0.75,
                )
        fig.suptitle(
            f"{process.capitalize()} interior snapshot discrepancies; grey = excluded/missing/flagged"
        )
        save(fig, f"02_{process}_differences")
    fig, axes = plt.subplots(2, 3, figsize=(13, 6), layout="constrained")
    for r, season in enumerate(["all", "winter"]):
        for c, process in enumerate(["advection", "obduction", "combined"]):
            values = [ds[f"{season}_{process}_rms_ratio"].values for ds in datasets]
            artist = map_panel(axes[r, c], values, f"{season}: {process}", ratio=True)
            fig.colorbar(
                artist,
                ax=axes[r, c],
                label="historical/model RMS",
                extend="max",
                shrink=0.75,
            )
    fig.suptitle(
        "Interior RMS ratios (log scale); grey = missing or model RMS ≤ 10⁻¹⁴ K/s; colour range 1/64–64"
    )
    save(fig, "03_rms_ratios")
    regions = [
        "Global",
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
    ]
    fig, axes = plt.subplots(len(regions), 3, figsize=(13, 11), layout="constrained")
    for r, region in enumerate(regions):
        for c, process in enumerate(["advection", "obduction", "combined"]):
            rows = [
                v
                for v in monthly
                if v["region"] == region
                and v["process"] == process
                and v["scope"] == "interior"
            ]
            ax = axes[r, c]
            for key, label in [
                ("model_K_s", "Model field"),
                ("historical_K_s", "ERA5 field"),
            ]:
                ax.plot(
                    np.arange(len(rows)),
                    [v[key] * 86400 for v in rows],
                    label=label,
                    lw=1,
                )
            ax.axhline(0, color="k", lw=0.4)
            ax.set(
                title=f"{region}: {process}",
                ylabel="K/day",
                xticks=[0, 12, 24, 36, 48, 59],
                xticklabels=["Feb79", "Feb80", "Feb81", "Feb82", "Feb83", "Jan84"],
            )
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(
        "Common-support area means of monthly instantaneous tendencies: reconstruction-safe interior"
    )
    save(fig, "04_regional_monthly")
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.5), layout="constrained")
    for c, season in enumerate(["all", "winter"]):
        values = []
        for ds in datasets:
            from ssta_model.analysis.transport_tendencies import season_sample

            a = ds.reinforces_model_obduction.values[season_sample(ds, season)]
            count = np.isfinite(a).sum(axis=0)
            mean = np.full(a.shape[1], np.nan)
            np.divide(np.nansum(a, axis=0), count, out=mean, where=count > 0)
            values.append(mean)
        artist = map_panel(
            axes[c],
            values,
            f"{season}: reinforcing active-obduction fraction",
            positive=True,
            limit=1,
        )
        fig.colorbar(artist, ax=axes[c], label="Fraction", shrink=0.75)
    artist = map_panel(
        axes[2],
        [ds.interior.values.astype(float) for ds in datasets],
        "Interior = 1; reconstruction boundary influence = 0",
        positive=True,
        limit=1,
        interior=False,
    )
    fig.colorbar(artist, ax=axes[2], label="Mask", shrink=0.75)
    fig.suptitle(
        "Historical-field obduction reinforcing the simulated anomaly: Θ′m O_o > 0"
    )
    save(fig, "05_obduction_reinforcement")
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
    names = [
        "H",
        "speed",
        "paired_lambda",
        "boundary_distance_cells",
        "model_gradient_rms",
        "historical_gradient_rms",
    ]
    labels = [
        "H (m)",
        "Mean speed (m/s)",
        "Paired rate (s⁻¹)",
        "Boundary index distance (cells)",
        "Model gradient RMS (K/m)",
        "Historical gradient RMS (K/m)",
    ]
    for ax, name, label in zip(axes.ravel(), names, labels):
        for h in ["north", "south"]:
            for process in ["advection", "obduction", "combined"]:
                rows = [
                    v
                    for v in relationships
                    if v["hemisphere"] == h
                    and v["season"] == "all"
                    and v["scope"] == "interior"
                    and v["process"] == process
                    and v["covariate"] == name
                    and v["area_m2"] > 0
                ]
                ax.plot(
                    [v["covariate_mean"] for v in rows],
                    [v["difference_rms_K_s"] * 86400 for v in rows],
                    marker="o",
                    ms=3,
                    label=f"{h} {process}",
                )
        ax.set(xlabel=label, ylabel="Area mean local RMS difference (K/day)")
        ax.grid(alpha=0.2)
    axes[0, 0].legend(fontsize=6)
    fig.suptitle(
        "Descriptive associations in interior; area-weighted quantile bins, all months"
    )
    save(fig, "06_physical_relationships")
