"""Compact S02 scientific figures; display geometry only, no model calculations."""

import json

import numpy as np
import xarray as xr


def figures(models, era, lat, lon, spatial, rows, monthly, reinforcement, root, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "savefig.dpi": 220})
    names = ["baseline", "a", "b", "c"]
    labels = {"baseline": "Baseline", "a": "S02-A", "b": "S02-B", "c": "S02-C"}

    def save(fig, name):
        fig.savefig(output / f"{name}.png", bbox_inches="tight")
        fig.savefig(output / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    def panel(ax, values, title, limit, positive=False, ratio=False):
        field = np.full((360, 720), np.nan)
        yy = np.floor((lat + 90) * 2).astype(int)
        xx = np.floor(((lon + 180) % 360) * 2).astype(int)
        field[yy, xx] = values
        im = ax.pcolormesh(
            np.arange(-179.75, 180, 0.5),
            np.arange(-89.75, 90, 0.5),
            field,
            shading="nearest",
            rasterized=True,
            cmap="RdBu_r" if ratio or not positive else "viridis",
            norm=LogNorm(0.125, 8) if ratio else None,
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
        ax.set_facecolor("#e5e5e5")
        return im

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
    for k, key in enumerate(["model_variance_K2", "rms_error_K"]):
        for j, season in enumerate(["all", "winter"]):
            values = [
                next(
                    float(r[key])
                    for r in rows
                    if r["experiment"] == v
                    and r["region"] == "Global"
                    and r["scope"] == "full_active_viewer"
                    and r["season"] == season
                )
                for v in names
            ]
            axes[k].bar(
                np.arange(4) + (j - 0.5) * 0.32, values, width=0.32, label=season
            )
        axes[k].set(
            xticks=np.arange(4),
            xticklabels=[labels[v] for v in names],
            ylabel="K²" if k == 0 else "K",
            title="Pooled area-time temperature variance"
            if k == 0
            else "RMSE against ERA5",
        )
        axes[k].legend()
    fig.suptitle(
        "All 60 integrated months; common active wet footprints, initialization excluded"
    )
    save(fig, "01_variance_rmse")
    fig, axes = plt.subplots(5, 2, figsize=(10, 13), layout="constrained")
    limit = np.nanpercentile(
        np.concatenate([spatial[v, s][1] for v in names for s in ["all", "winter"]]), 99
    )
    for i, v in enumerate([*names, "ERA5"]):
        for j, s in enumerate(["all", "winter"]):
            value = spatial["baseline", s][2] if v == "ERA5" else spatial[v, s][1]
            im = panel(
                axes[i, j], value, f"{labels.get(v, v)} · {s}", limit, positive=True
            )
            fig.colorbar(
                im, ax=axes[i, j], label="Temporal std (K)", extend="max", shrink=0.7
            )
    fig.suptitle(
        "Local temporal standard deviation; shared scale; winter DJF north / JJA south"
    )
    save(fig, "02_temporal_std")
    fig, axes = plt.subplots(4, 2, figsize=(10, 11), layout="constrained")
    for i, v in enumerate(names):
        for j, s in enumerate(["all", "winter"]):
            std, obs = spatial[v, s][1:]
            ratio = np.full_like(std, np.nan)
            np.divide(std, obs, out=ratio, where=obs > 1e-8)
            im = panel(axes[i, j], ratio, f"{labels[v]} · {s}", 8, ratio=True)
            fig.colorbar(
                im,
                ax=axes[i, j],
                label="Model/ERA5 temporal std",
                extend="both",
                shrink=0.7,
            )
    fig.suptitle(
        "Local variability amplitude ratios (log scale); ERA5 std ≤ 10⁻⁸ K masked"
    )
    save(fig, "03_variability_ratio")
    fig, axes = plt.subplots(3, 3, figsize=(13, 8), layout="constrained")
    differences = {v: models[v][1:] - models["baseline"][1:] for v in ["a", "b", "c"]}
    limit = np.nanpercentile(
        np.concatenate([abs(d).ravel()[::10] for d in differences.values()]), 99
    )
    for i, v in enumerate(["a", "b", "c"]):
        d = differences[v]
        from ssta_model.analysis.historical_transport import samples

        winter = samples(
            np.arange("1979-02", "1984-02", dtype="datetime64[M]"), lat, "winter"
        )
        values = [
            d.mean(axis=0),
            np.sqrt(np.mean(d * d, axis=0)),
            np.sqrt(np.sum(np.where(winter, d * d, 0), axis=0) / winter.sum(axis=0)),
        ]
        for j, (value, title) in enumerate(
            zip(values, ["All-month signed mean", "All-month RMS", "Winter RMS"])
        ):
            im = panel(
                axes[i, j],
                value,
                f"{labels[v]} − Baseline · {title}",
                limit,
                positive=j > 0,
            )
            fig.colorbar(
                im,
                ax=axes[i, j],
                label="K",
                extend="both" if j == 0 else "max",
                shrink=0.7,
            )
    save(fig, "04_differences_from_baseline")
    fig, axes = plt.subplots(5, 1, figsize=(12, 11), layout="constrained")
    for ax, region in zip(
        axes,
        [
            "Global",
            "North Atlantic",
            "North Pacific",
            "South Atlantic",
            "Southern Indian Ocean",
        ],
    ):
        for v in names:
            records = [
                r
                for r in monthly
                if r["experiment"] == v
                and r["region"] == region
                and r["scope"] == "full_active_viewer"
            ]
            ax.plot([r["model_K"] for r in records], label=labels[v], lw=1)
        ax.plot([r["ERA5_K"] for r in records], label="ERA5", color="black", lw=1.2)
        ax.set(
            title=region,
            ylabel="Area mean anomaly (K)",
            xticks=[0, 12, 24, 36, 48, 59],
            xticklabels=["Feb79", "Feb80", "Feb81", "Feb82", "Feb83", "Jan84"],
        )
        ax.axhline(0, color="grey", lw=0.5)
    axes[0].legend(ncols=5)
    save(fig, "05_regional_series")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4), layout="constrained")
    keys = [
        "atmospheric_forcing_J",
        "ekman_mean_gradient_J",
        "air_sea_damping_J",
        "horizontal_diffusion_J",
        "horizontal_advective_flux_J",
        "advection_divergence_correction_J",
        "obduction_damping_J",
        "prescribed_advection_J",
        "prescribed_obduction_J",
    ]
    budgets = {
        v: json.loads(
            (root / f"runs/pinned_experiments/s02_{v}/budgets.json").read_text()
        )
        for v in ["a", "b", "c"]
    }
    baseline = json.loads(
        (root / "runs/pinned_experiments/baseline_sst/summary.json").read_text()
    )["diagnostics"]
    budgets["baseline"] = {h: baseline[h]["model"] for h in ["north", "south"]}
    for i, key in enumerate(keys):
        values = [
            sum(r.get(key, 0) for series in budgets[v].values() for r in series) / 1e21
            for v in names
        ]
        axes[0].bar(
            np.arange(4) + (i - 4) * 0.085,
            values,
            width=0.085,
            label=key.removesuffix("_J"),
        )
    axes[0].set(
        xticks=np.arange(4),
        xticklabels=[labels[v] for v in names],
        ylabel="Signed integrated energy (10²¹ J)",
        title="Actual integrated process ledgers",
    )
    axes[0].axhline(0, color="k", lw=0.4)
    for v in names:
        change = np.sum(
            [
                [r["heat_content_change_J"] for r in series]
                for series in budgets[v].values()
            ],
            axis=0,
        )
        axes[1].plot(np.cumsum(change) / 1e21, label=labels[v])
    axes[1].set(
        ylabel="Cumulative heat-content change (10²¹ J)",
        xlabel="Integrated month",
        title="Actual heat-content response",
    )
    axes[1].legend()
    axes[0].legend(fontsize=6, ncols=2)
    save(fig, "06_heat_budgets")
    # Reconstruction-safe interior reinforcement on the computational grid.
    fig, axes = plt.subplots(3, 2, figsize=(11, 8), layout="constrained")
    for i, v in enumerate(["a", "b", "c"]):
        for j, season in enumerate(["all", "winter"]):
            for h in ["north", "south"]:
                with xr.open_dataset(
                    root / f"runs/pinned_experiments/s02_{v}/model/{h}.nc"
                ) as source:
                    latitude, longitude = (
                        source.latitude.values,
                        source.longitude.values,
                    )
                    shape = (len(latitude), len(longitude))
                with xr.open_dataset(
                    root / f"runs/pinned_experiments/s02_{v}/model/{h}_transport.nc"
                ) as source:
                    a = source.obduction_reinforces.values[1:]
                    use = (
                        np.ones(60, bool)
                        if season == "all"
                        else np.isin(
                            np.arange(
                                "1979-02", "1984-02", dtype="datetime64[M]"
                            ).astype(int)
                            % 12
                            + 1,
                            [12, 1, 2] if h == "north" else [6, 7, 8],
                        )
                    )
                    count = np.isfinite(a[use]).sum(axis=0)
                    value = np.full(a.shape[1], np.nan)
                    np.divide(
                        np.nansum(a[use], axis=0), count, out=value, where=count > 0
                    )
                    value[source.interior.values == 0] = np.nan
                    field = np.full(shape, np.nan)
                    field.ravel()[source.native_index.values] = value
                    x = (longitude + 180) % 360 - 180
                    order = np.argsort(x)
                    im = axes[i, j].pcolormesh(
                        x[order],
                        latitude,
                        field[:, order],
                        shading="nearest",
                        rasterized=True,
                        cmap="viridis",
                        vmin=0,
                        vmax=1,
                    )
            axes[i, j].set(
                xlim=(-180, 180),
                ylim=(-85, 85),
                title=f"{labels[v]} · {season}",
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            axes[i, j].set_facecolor("#e5e5e5")
            fig.colorbar(im, ax=axes[i, j], label="Reinforcing fraction", shrink=0.7)
    fig.suptitle(
        "Actual selected obduction source reinforcing saved model anomalies; active obduction interior"
    )
    save(fig, "07_obduction_reinforcement")
