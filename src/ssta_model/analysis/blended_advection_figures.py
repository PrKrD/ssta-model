"""S04 sensitivity and field figures on shared comparison scales."""

import json

import numpy as np
import xarray as xr


def figures(
    rows,
    extremes,
    gradrows,
    spatial,
    model,
    era,
    lat,
    lon,
    monthly,
    local,
    locations,
    root,
    output,
):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    labels = ["baseline", "a", "b", "c", "s02_a"]
    alphas = [0.0, 0.1, 0.25, 0.5, 1.0]
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        fig.savefig(output / f"{name}.png", bbox_inches="tight")
        fig.savefig(output / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    for season in ["all", "winter"]:
        fig, axes = plt.subplots(2, 4, figsize=(15, 7), layout="constrained")
        for ax, key, title in zip(
            axes.ravel(),
            [
                "rms_error_K",
                "weighted_correlation",
                "model_variance_K2",
                "temporal_std_rms_amplitude_ratio",
                "gradient_rms_K_m",
                "maximum_abs_K",
                "exceedance_5K",
                "deviation_from_linear_interpolation_rms_K",
            ],
            [
                "ERA5 RMSE (K)",
                "Pooled weighted correlation",
                "Pooled variance (K²)",
                "Temporal amplitude ratio",
                "Gradient RMS (K/100 km)",
                "Maximum |anomaly| (K)",
                "Area-time fraction |anomaly| > 5 K",
                "Deviation from linear endpoint response (K)",
            ],
        ):
            if key in ["gradient_rms_K_m", "maximum_abs_K", "exceedance_5K"]:
                selected = [
                    next(
                        r for r in extremes if r["alpha"] == a and r["season"] == season
                    )
                    for a in alphas
                ]
                values = [
                    r[key] * (1e5 if key == "gradient_rms_K_m" else 1) for r in selected
                ]
                ax.plot(alphas, values, marker="o", label="Full active computational")
            else:
                for scope in ["full_active_viewer", "supported_interior"]:
                    selected = [
                        next(
                            r
                            for r in rows
                            if r["alpha"] == a
                            and r["scope"] == scope
                            and r["region"] == "Global"
                            and r["season"] == season
                        )
                        for a in alphas
                    ]
                    ax.plot(alphas, [r[key] for r in selected], marker="o", label=scope)
            ax.set(xlabel="Historical weight α", title=title)
            ax.grid(alpha=0.2)
        axes[0, 0].legend(fontsize=7)
        fig.suptitle(
            f"S04 {season} sensitivity; initialized month excluded; empirical weights"
        )
        save(fig, "01_sensitivity_" + season)

    def panel(ax, value, title, limit, ratio=False):
        field = np.full((360, 720), np.nan)
        yy = np.floor((lat + 90) * 2).astype(int)
        xx = np.floor(((lon + 180) % 360) * 2).astype(int)
        field[yy, xx] = value
        im = ax.pcolormesh(
            np.arange(-179.75, 180, 0.5),
            np.arange(-89.75, 90, 0.5),
            field,
            shading="nearest",
            rasterized=True,
            cmap="RdBu_r" if ratio else "viridis",
            norm=LogNorm(0.125, 8) if ratio else None,
            vmin=None if ratio else 0,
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

    for ratio in [False, True]:
        fig, axes = plt.subplots(5, 2, figsize=(11, 13), layout="constrained")
        limit = np.nanpercentile(
            np.concatenate(
                [spatial[v, s][1] for v in labels for s in ["all", "winter"]]
            ),
            99,
        )
        for i, (label, a) in enumerate(zip(labels, alphas)):
            for j, s in enumerate(["all", "winter"]):
                std, obs = spatial[label, s][1:]
                values = std.copy()
                if ratio:
                    values[:] = np.nan
                    np.divide(std, obs, out=values, where=obs > 1e-8)
                im = panel(axes[i, j], values, f"α={a:g} · {s}", limit, ratio=ratio)
                fig.colorbar(
                    im,
                    ax=axes[i, j],
                    label="Model/ERA5 temporal std" if ratio else "Temporal std (K)",
                    extend="both" if ratio else "max",
                    shrink=0.7,
                )
        save(fig, "03_variability_ratio" if ratio else "02_temporal_std")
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
        for a in alphas:
            rr = [
                r
                for r in monthly
                if r["alpha"] == a
                and r["region"] == region
                and r["scope"] == "full_active_viewer"
            ]
            ax.plot([r["temperature_K"] for r in rr], label=f"α={a:g}")
        ax.plot([r["ERA5_K"] for r in rr], label="ERA5", color="k")
        ax.set(title=region, ylabel="Anomaly (K)", xlabel="Integrated month")
        ax.axhline(0, color="grey", lw=0.5)
    axes[0].legend(ncols=6, fontsize=7)
    save(fig, "05_regional_series")
    chosen = [r for r in locations if r["selection"] != "principal_5x5_window"][:9]
    fig, axes = plt.subplots(3, 3, figsize=(14, 10), layout="constrained")
    for ax, loc in zip(axes.ravel(), chosen):
        for a in alphas:
            rr = sorted(
                [r for r in local if r["id"] == loc["id"] and r["alpha"] == a],
                key=lambda r: r["month"],
            )
            ax.plot([r["temperature_K"] for r in rr], label=f"α={a:g}")
        ax.set(
            title=f"{loc['latitude']}°, {loc['longitude']}°",
            xlabel="Saved month, January 1979 = 0",
            ylabel="Anomaly (K)",
        )
    axes.ravel()[0].legend(fontsize=7)
    save(fig, "06_s03_location_series")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    for h in ["north", "south"]:
        for scope in ["supported_interior", "boundary_influenced"]:
            rr = [
                next(
                    r
                    for r in gradrows
                    if r["alpha"] == a
                    and r["season"] == "all"
                    and r["hemisphere"] == h
                    and r["scope"] == scope
                    and r["region"] == "Global"
                )
                for a in alphas
            ]
            axes[0].plot(
                alphas,
                [r["maximum_abs_K"] for r in rr],
                marker="o",
                label=h + " " + scope,
            )
            axes[1].plot(
                alphas,
                [r["exceedance_3K"] for r in rr],
                marker="o",
                label=h + " " + scope,
            )
    axes[0].set(xlabel="α", ylabel="Maximum |anomaly| (K)")
    axes[0].legend(fontsize=7)
    axes[1].set(xlabel="α", ylabel="Area-time fraction |anomaly| > 3 K")
    save(fig, "07_boundary_sensitivity")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4), layout="constrained")
    for a, label in zip(alphas, labels):
        folder = root / (
            "runs/pinned_experiments/baseline_sst"
            if a == 0
            else "runs/pinned_experiments/s02_a"
            if a == 1
            else f"runs/pinned_experiments/s04_{label}"
        )
        if a == 0:
            original = json.loads((folder / "summary.json").read_text())["diagnostics"]
            budgets = {h: original[h]["model"] for h in ["north", "south"]}
        else:
            budgets = json.loads((folder / "budgets.json").read_text())
        records = [r for rr in budgets.values() for r in rr]
        for k, key in enumerate(
            [
                "atmospheric_forcing_J",
                "ekman_mean_gradient_J",
                "air_sea_damping_J",
                "obduction_damping_J",
                "prescribed_advection_J",
            ]
        ):
            axes[0].scatter(
                a,
                sum(r.get(key, 0) for r in records) / 1e21,
                marker=["o", "s", "^", "v", "x"][k],
                label=key if a == 0 else None,
            )
        axes[1].scatter(
            a,
            sum(
                r.get("horizontal_advective_flux_J", 0)
                + r.get("advection_divergence_correction_J", 0)
                for r in records
            )
            / 1e21,
            label=f"α={a:g}",
        )
    axes[0].set(
        xlabel="α",
        ylabel="Signed integrated energy (10²¹ J)",
        title="Separate sources, damping and obduction",
    )
    axes[0].legend(fontsize=7)
    axes[1].set(
        xlabel="α",
        ylabel="Signed energy (10²¹ J)",
        title="Weighted prognostic flux plus divergence correction",
    )
    save(fig, "08_heat_budgets")
    fig, axes = plt.subplots(5, 2, figsize=(11, 13), layout="constrained")
    # Display projected gradient RMS only on complete common supported overlap;
    # compute it from saved scientific gradient fields, never from viewer tiles.
    gradient_fields = []
    from ssta_model.historical_transport import load_context

    context = load_context(root)
    denominator = np.load(context["cache"] / "display_area.npy")
    for label in labels:
        total = np.zeros(len(lat))
        valid_area = np.zeros(len(lat))
        for h, item in context["hemispheres"].items():
            if label in ["a", "b", "c"]:
                with xr.open_dataset(
                    root / f"runs/pinned_experiments/s04_{label}/model/{h}_transport.nc"
                ) as d:
                    g = d.gradient_magnitude.values[1:]
            else:
                from ssta_model.physics.ekman_mean_gradient import spherical_gradient

                source = (
                    item["baseline"].sst_anomaly.values
                    if label == "baseline"
                    else xr.load_dataset(
                        root / f"runs/pinned_experiments/s02_a/model/{h}.nc"
                    ).sst_anomaly.values
                )
                ordinary = abs(item["data"]["latitude"]) != 90
                g = np.full_like(source[1:], np.nan)
                for j, state in enumerate(source[1:]):
                    gx, gy = spherical_gradient(
                        state[ordinary],
                        item["data"]["latitude"][ordinary],
                        item["data"]["longitude"],
                        item["data"]["active"][ordinary],
                    )
                    g[j, ordinary] = np.hypot(gx, gy)
            finite = np.isfinite(g).all(axis=0)
            value = np.sqrt(np.mean(np.where(np.isfinite(g), g * g, 0), axis=0))
            value[~finite] = np.nan
            total += item["weights"] @ np.where(finite, value, 0).ravel()
            valid_area += item["weights"] @ finite.ravel().astype(float)
        value = np.full(len(lat), np.nan)
        np.divide(
            total,
            valid_area,
            out=value,
            where=(valid_area >= denominator * (1 - 1e-12)) & (denominator > 0),
        )
        gradient_fields.append(value * 1e5)
    limit = np.nanpercentile(np.concatenate(gradient_fields), 99)
    for i, (value, a) in enumerate(zip(gradient_fields, alphas)):
        im = panel(axes[i, 0], value, f"α={a:g} · gradient RMS", limit)
        fig.colorbar(im, ax=axes[i, 0], label="K/100 km", extend="max", shrink=0.7)
        linear = (1 - a) * model["baseline"][1:] + a * model["s02_a"][1:]
        difference = model[labels[i]][1:] - linear
        delta = np.sqrt(
            np.mean(np.where(np.isfinite(difference), difference**2, 0), axis=0)
        )
        delta[~np.isfinite(difference).all(axis=0)] = np.nan
        im = panel(axes[i, 1], delta, f"α={a:g} · nonlinear response RMS", 0.5)
        fig.colorbar(im, ax=axes[i, 1], label="K", extend="max", shrink=0.7)
    save(fig, "04_gradients_and_linear_response")
