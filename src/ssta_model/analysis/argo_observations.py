"""Five focused observational verification figure families, without model skill."""

import numpy as np

from ssta_model.boundary_consistency import write_json
from ssta_model.data.argo_fixed_layer import apply_vertical, vertical_weights


def figures(out, source, depths, geometry, primary, secondary, report):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    destination = out / "figures"
    destination.mkdir(exist_ok=False)
    lat = primary.latitude.values
    lon = primary.longitude.values
    shape = (len(lat), len(lon))
    common = primary.common_support.values == 1

    def draw(ax, values, title, units, limit=None, positive=False):
        v = np.ma.masked_invalid(np.asarray(values).reshape(shape))
        if limit is None:
            limit = float(np.nanmax(abs(v))) or 1
        im = ax.pcolormesh(
            lon,
            lat,
            v,
            cmap="viridis" if positive else "RdBu_r",
            vmin=0 if positive else -limit,
            vmax=limit,
            shading="nearest",
            rasterized=True,
        )
        ax.set(
            title=title,
            xlabel="Longitude °E",
            ylabel="Latitude °N",
            facecolor="#d0d0d0",
        )
        plt.colorbar(im, ax=ax, label=units, shrink=0.8)

    def save(fig, name):
        fig.suptitle(
            "O01 · mapped RG source temperature · potential-temperature convention not certified",
            fontsize=11,
        )
        for ext in ["png", "pdf"]:
            fig.savefig(destination / f"{name}.{ext}", dpi=150, bbox_inches="tight")
        plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(17, 10), layout="constrained")
    draw(
        axes[0, 0],
        geometry["H_effective"],
        "Unchanged native-H active-area mean",
        "m",
        positive=True,
    )
    draw(
        axes[0, 1],
        geometry["H_spread"],
        "Within-footprint native H spread",
        "m",
        positive=True,
    )
    draw(
        axes[0, 2],
        geometry["total_area"] / geometry["footprint_area"],
        "Original active model overlap",
        "fraction",
        1,
        True,
    )
    draw(
        axes[1, 0],
        primary.full_layer_available.mean("time"),
        "Monthly full-layer availability",
        "fraction",
        1,
        True,
    )
    reasons = np.zeros(shape)
    reasons[geometry["total_area"].reshape(shape) == 0] = np.nan
    reasons[(geometry["total_area"].reshape(shape) > 0) & ~common] = 2
    reasons[common] = 1
    draw(
        axes[1, 1],
        reasons,
        "1 common;2 missing required source support",
        "category",
        2,
        True,
    )
    draw(
        axes[1, 2],
        np.where(
            common,
            geometry["E3_area"].reshape(shape)
            / np.maximum(geometry["total_area"].reshape(shape), 1),
            np.nan,
        ),
        "E3 fraction; fringe not excluded",
        "fraction",
        1,
        True,
    )
    save(fig, "01_geometry_coverage")
    authoritative_H_figure(out, primary, geometry)
    # Deterministic first-month examples; no selection on model agreement.
    H = geometry["H_effective"]
    use = np.flatnonzero(common.ravel())
    profile = (
        source.ARGO_TEMPERATURE_ANOMALY.isel(TIME=0)
        .transpose("PRESSURE", "LATITUDE", "LONGITUDE")
        .values.astype(float)
        .reshape(len(depths), -1)
    )
    shallow = use[np.argmin(abs(H[use] - np.percentile(H[use], 10)))]
    deep = use[np.argmax(H[use])]
    vertical_structure = abs(profile[0] - profile[10])
    structured = use[np.nanargmax(vertical_structure[use])]
    examples = [
        ("Shallow H", shallow),
        ("Deep H", deep),
        ("Strong source-anomaly vertical structure", structured),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 6), layout="constrained")
    records = []
    for ax, (name, index) in zip(axes, examples):
        z = depths[:, index]
        t = profile[:, index]
        h = H[index]
        mean = apply_vertical(t[:, None], vertical_weights(z[:, None], np.array([h])))[
            0
        ]
        ax.plot(t, z, label="Actual RG reference-relative profile")
        ax.axhline(h, color="black", ls="--", label=f"Representative H={h:.1f}m")
        ax.axvline(mean, color="tab:red", label=f"Layer mean={mean:.4f}K")
        ax.set(
            ylim=(min(z[-1], max(150, h * 1.2)), 0),
            title=name,
            xlabel="Source temperature relative to RG mean / K",
            ylabel="Depth / m",
        )
        ax.legend(fontsize=7)
        y, x = np.unravel_index(index, shape)
        records.append(
            {
                "selection": name,
                "month": str(primary.time.values[0]),
                "latitude": float(lat[y]),
                "longitude": float(lon[x]),
                "representative_H_m": float(h),
                "reference_relative_layer_mean_K": float(mean),
            }
        )
    save(fig, "02_real_profile_integration")
    write_json(out / "real_profile_examples.json", records)
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), layout="constrained")
    c = primary.source_temperature_climatology_reference_relative.values
    limit = float(np.nanmax(abs(c[[0, 3, 6, 9]])))
    for ax, m in zip(axes.ravel(), [1, 4, 7, 10]):
        draw(
            ax, c[m - 1], f"Calendar month{m}: source-relative climatology", "K", limit
        )
    save(fig, "03_seasonal_reference_relative_climatology")
    fig, axes = plt.subplots(2, 3, figsize=(18, 10), layout="constrained")
    a = primary.source_temperature_prime.values
    for ax, index in zip(axes[0], [0, len(a) // 2, len(a) - 1]):
        draw(
            ax,
            a[index],
            str(primary.time.values[index])[:10] + " deseasonalised",
            "K",
            2,
        )
    draw(
        axes[1, 0],
        primary.local_temporal_standard_deviation,
        "Local temporal standard deviation",
        "K",
        1,
        True,
    )
    for name, series in report["regions"].items():
        axes[1, 1].plot(primary.time.values, series, label=name)
    axes[1, 1].set(title="Established geographic regional area means", ylabel="K")
    axes[1, 1].legend(fontsize=6)
    axes[1, 1].tick_params(axis="x", rotation=25)
    for key in ["mean", "rms"]:
        axes[1, 2].plot(
            primary.time.values,
            [r["modeled_extratropics"][key] for r in report["monthly"]],
            label=key,
        )
    axes[1, 2].set(title="Modeled-domain observational monthly statistics", ylabel="K")
    axes[1, 2].legend()
    axes[1, 2].tick_params(axis="x", rotation=25)
    save(fig, "04_observational_anomaly_characteristics")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), layout="constrained")
    diff = a - secondary.source_temperature_prime.values
    draw(
        axes[0, 0],
        np.sqrt(np.mean(diff**2, axis=0)),
        "Primary minus representative-H anomaly RMS",
        "K",
        positive=True,
    )
    draw(
        axes[0, 1],
        np.var(a, axis=0) - np.var(secondary.source_temperature_prime.values, axis=0),
        "Local temporal variance difference",
        "K²",
    )
    draw(
        axes[1, 0],
        np.sqrt(
            np.mean(
                (c - secondary.source_temperature_climatology_reference_relative.values)
                ** 2,
                axis=0,
            )
        ),
        "Reference-relative climatology RMS difference",
        "K",
        positive=True,
    )
    x = geometry["H_spread"].reshape(shape)[common]
    y = np.sqrt(np.mean(diff[:, common] ** 2, axis=0))
    axes[1, 1].hexbin(x, y, gridsize=45, mincnt=1, cmap="viridis")
    axes[1, 1].set(
        xlabel="Within-footprint native H std / m",
        ylabel="Anomaly RMS difference / K",
        title="H heterogeneity sensitivity; no model fitting",
    )
    save(fig, "05_observation_operator_sensitivity")


def authoritative_H_figure(out, primary, geometry):
    """Compare the actual unchanged native H with its footprint area mean."""
    import matplotlib.pyplot as plt
    import xarray as xr

    root = out.parents[2]
    fig, axes = plt.subplots(1, 2, figsize=(15, 6), layout="constrained")
    limit = max(x["H_max_m"] for x in geometry["native"].values())
    for h in ["north", "south"]:
        with xr.open_dataset(
            root / f"data/processed/{h}_surface_h_era5_bilinear.nc"
        ) as d:
            H, lat, lon = (
                d.H.values,
                d.latitude.values,
                (d.longitude.values + 180) % 360 - 180,
            )
        with xr.open_dataset(
            root / "data/processed/mean_circulation_era5_1979_2025.nc"
        ) as d:
            active = d.model_active.sel(latitude=lat).values == 1
        order = np.argsort(lon)
        im = axes[0].pcolormesh(
            lon[order],
            lat,
            np.where(active, H, np.nan)[:, order],
            vmin=0,
            vmax=limit,
            cmap="viridis",
            shading="nearest",
            rasterized=True,
        )
    axes[0].set(
        title="Authoritative V02-R native 0.25° H",
        xlabel="Longitude °E",
        ylabel="Latitude °N",
        facecolor="#d0d0d0",
    )
    im = axes[1].pcolormesh(
        primary.longitude,
        primary.latitude,
        primary.H_effective,
        vmin=0,
        vmax=limit,
        cmap="viridis",
        shading="nearest",
        rasterized=True,
    )
    axes[1].set(
        title="Active-area-weighted H on Argo footprints",
        xlabel="Longitude °E",
        ylabel="Latitude °N",
        facecolor="#d0d0d0",
    )
    fig.colorbar(im, ax=axes.tolist(), label="Fixed H / m")
    for ext in ["png", "pdf"]:
        fig.savefig(
            out / "figures" / f"01b_authoritative_native_H.{ext}",
            dpi=150,
            bbox_inches="tight",
        )
    plt.close(fig)
