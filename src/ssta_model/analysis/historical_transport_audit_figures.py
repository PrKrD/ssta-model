"""Publication figures for the read-only S03 audit."""

import numpy as np


def figures(datasets, locations, series, faces, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def save(fig, name):
        fig.savefig(output / f"{name}.png", bbox_inches="tight")
        fig.savefig(output / f"{name}.pdf", bbox_inches="tight")
        plt.close(fig)

    selected = [r for r in locations if r["selection"] != "principal_5x5_window"]
    principal = next(r for r in selected if "principal_extreme" in r["selection"])

    def records(location, case):
        return sorted(
            [
                r
                for r in series
                if r["id"] == location["id"] and r["experiment"] == case
            ],
            key=lambda r: r["month"],
        )

    fig, axes = plt.subplots(3, 3, figsize=(15, 10), layout="constrained")
    for ax, loc in zip(axes.ravel(), selected[:9]):
        for case in ["baseline", "a", "b", "c"]:
            rr = records(loc, case)
            ax.plot([r["temperature_K"] for r in rr], label=case)
        ax.plot(
            [r["historical_temperature_K"] for r in rr], color="k", label="ERA5", lw=1
        )
        ax.set(
            title=f"{loc['latitude']:.3f}°, {loc['longitude']:.3f}° · {loc['selection'][:35]}",
            ylabel="Anomaly (K)",
            xlabel="Saved month, January 1979 = 0",
        )
    axes.ravel()[0].legend(ncols=5, fontsize=7)
    save(fig, "01_representative_temperature_series")
    rr = records(principal, "a")[1:]
    fig, axes = plt.subplots(2, 1, figsize=(12, 7), layout="constrained")
    for key in [
        "historical_advection_K_day",
        "open_inflow_K_day",
        "shared_faces_K_day",
        "historical_boundary_counterfactual_K_day",
    ]:
        axes[0].plot([r[key] for r in rr], label=key.removesuffix("_K_day"))
    for key in [
        "atmospheric_K_day",
        "ekman_K_day",
        "surface_damping_K_day",
        "diffusion_snapshot_K_day",
        "prognostic_obduction_K_day",
        "prognostic_advection_K_day",
    ]:
        axes[1].plot([r[key] for r in rr], label=key.removesuffix("_K_day"))
    for ax in axes:
        ax.set(ylabel="K/day", xlabel="Integrated month, February 1979 = 0")
        ax.axhline(0, color="k", lw=0.5)
        ax.legend(fontsize=7, ncols=3)
    fig.suptitle(
        "Principal extreme cell: exact prescribed sources versus saved-endpoint tendencies (not local integrated budgets)"
    )
    save(fig, "02_principal_processes")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4), layout="constrained")
    for loc in selected[:9]:
        rr = records(loc, "a")
        axes[0].plot(
            [r["exact_cumulative_historical_advection_K"] for r in rr], label=loc["id"]
        )
    for h, ds in datasets:
        locs = [r for r in selected if r["hemisphere"] == h]
        for loc in locs:
            j = int(np.flatnonzero(ds.native_index.values == loc["native_index"])[0])
            axes[1].scatter(
                ds.mean_component_cumulative.values[j],
                ds.varying_component_cumulative.values[j],
                label=loc["id"],
            )
    axes[0].set(ylabel="Accumulated prescribed contribution (K)", xlabel="Saved month")
    axes[0].legend(fontsize=6, ncols=3)
    axes[1].set(
        xlabel="Equal-month mean component × total duration (K)",
        ylabel="Time-varying component calendar integral (K)",
    )
    fig.suptitle(
        "Exact prescribed-source accumulation before balancing processes; not model temperature change"
    )
    save(fig, "03_source_accumulation")

    def map(ax, name, title, unit, limit, positive=False):
        for _, ds in datasets:
            values = ds[name].values
            if values.ndim == 2:
                values = values.mean(axis=0)
            if unit == "K/day":
                values = values * 86400
            field = np.full((360, 720), np.nan)
            yy = np.floor((ds.latitude.values + 90) * 2).astype(int)
            xx = np.floor(((ds.longitude.values + 180) % 360) * 2).astype(int)
            field[yy, xx] = values
            im = ax.pcolormesh(
                np.arange(-179.75, 180, 0.5),
                np.arange(-89.75, 90, 0.5),
                field,
                shading="nearest",
                rasterized=True,
                cmap="viridis" if positive else "RdBu_r",
                vmin=0 if positive else -limit,
                vmax=limit,
            )
        ax.set(
            xlim=(-180, 180),
            ylim=(-85, 85),
            title=title,
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#e5e5e5")
        fig.colorbar(
            im, ax=ax, label=unit, extend="max" if positive else "both", shrink=0.75
        )

    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for ax, name, title, unit in zip(
        axes.ravel(),
        ["mean", "rms", "cumulative_signed", "lag_one"],
        [
            "Signed temporal mean",
            "Temporal RMS",
            "Calendar cumulative signed contribution",
            "Raw lag-one correlation",
        ],
        ["K/day", "K/day", "K", "1"],
    ):
        values = np.concatenate([ds[name].values for _, ds in datasets])
        limit = (
            1
            if name == "lag_one"
            else float(np.nanpercentile(abs(values), 99))
            * (86400 if unit == "K/day" else 1)
        )
        map(ax, name, title, unit, limit, positive=name == "rms")
    save(fig, "04_source_maps")
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for ax, name, title in zip(
        axes.ravel(),
        ["open_inflow", "shared", "counterfactual_difference", "interior"],
        [
            "Direct artificial inflow mean",
            "Internal shared-face mean",
            "Historical-boundary minus original mean",
            "Reconstruction-safe interior = 1",
        ],
    ):
        values = np.concatenate(
            [
                ds[name].values.mean(axis=0) if ds[name].ndim == 2 else ds[name].values
                for _, ds in datasets
            ]
        )
        limit = (
            1
            if name == "interior"
            else float(np.nanpercentile(abs(values), 99)) * 86400
        )
        map(
            ax,
            name,
            title,
            "1" if name == "interior" else "K/day",
            max(limit, 1e-12),
            positive=name == "interior",
        )
    save(fig, "05_boundary_maps")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    for h, ds in datasets:
        x = ds.tau_local_A.values / 86400
        y = ds.maximum_absolute_A.values
        prediction = abs(ds.equilibrium_mean_source_A.values)
        choose = np.arange(0, len(x), 15)
        axes[0].scatter(x[choose], y[choose], s=2, alpha=0.3, label=h)
        axes[1].scatter(prediction[choose], y[choose], s=2, alpha=0.3, label=h)
    axes[0].set(
        xlabel="Surface + obduction timescale A (days)",
        ylabel="Maximum |S02-A anomaly| (K)",
    )
    axes[0].legend()
    axes[1].set(
        xlabel="|Mean source × local timescale| (K)",
        ylabel="Maximum |S02-A anomaly| (K)",
    )
    fig.suptitle(
        "Illustrative local balance: omits diffusion, other forcing and spatial coupling; deterministic index subsample"
    )
    save(fig, "06_timescale_source_balance")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    for ax, case in zip(axes, ["A", "C"]):
        for h, ds in datasets:
            for label, mask in [
                ("interior", ds.interior.values == 1),
                ("boundary influenced", ds.interior.values == 0),
            ]:
                values = ds["maximum_absolute_" + case].values[mask]
                w = ds.area.values[mask]
                order = np.argsort(values)
                ax.plot(
                    values[order], np.cumsum(w[order]) / w.sum(), label=h + " " + label
                )
        ax.set(
            xlabel=f"Maximum |S02-{case} anomaly| over 60 months (K)",
            ylabel="Cumulative supported area fraction",
        )
        ax.legend(fontsize=7)
    save(fig, "07_interior_boundary_extremes")
