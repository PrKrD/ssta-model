"""Seven V01 verification/coverage figure families; no SST-skill or viewer assets."""

import csv
import json

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_coverage import CAUSES


def run(root, out, assessment):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    plt.rcParams.update({"font.size": 9, "savefig.dpi": 220})

    def read(path):
        return list(csv.DictReader(path.open()))

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(assessment / f"{name}.{ext}", bbox_inches="tight")
        plt.close(fig)

    def map_field(ax, lat, lon, field, **kwargs):
        lo = (np.asarray(lon) + 180) % 360 - 180
        order = np.argsort(lo)
        im = ax.pcolormesh(
            lo[order],
            lat,
            np.asarray(field)[:, order],
            shading="nearest",
            rasterized=True,
            **kwargs,
        )
        ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)", xlim=(-180, 180))
        ax.set_facecolor("#e8e8e8")
        return im

    summary = json.loads((out / "paint/summary.json").read_text())
    labels = [r["region"].replace("_", " ") for r in summary]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    remaining = np.array([r["final_heat_J"] / r["initial_heat_J"] for r in summary])
    export = np.array([r["cumulative_export_J"] / r["initial_heat_J"] for r in summary])
    correction = np.array(
        [
            -r["cumulative_divergence_correction_J"] / r["initial_heat_J"]
            for r in summary
        ]
    )
    x = np.arange(4)
    axes[0].bar(x, remaining, label="Remaining signed heat")
    axes[0].bar(x, export, bottom=remaining, label="External export")
    axes[0].bar(
        x, correction, bottom=remaining + export, label="Divergence-correction loss"
    )
    axes[0].set(
        xticks=x,
        xticklabels=labels,
        ylabel="Fraction of initial anomalous heat",
        title="Existing five-year variable-Ekman paint drops",
    )
    axes[0].tick_params(axis="x", rotation=25)
    axes[0].legend(fontsize=7)
    for r in summary:
        rows = read(out / "paint" / f"{r['region']}.csv")
        days = [float(v["elapsed_days"]) for v in rows]
        axes[1].plot(days, [float(v["peak_K"]) for v in rows], label=r["region"])
        axes[2].plot(
            days, [float(v["absolute_spread_km"]) for v in rows], label=r["region"]
        )
    axes[1].set(
        xlabel="Days",
        ylabel="Peak anomaly (K)",
        title="Peak loss is not integrated heat loss",
    )
    axes[2].set(
        xlabel="Days",
        ylabel="Volume/absolute-anomaly spread (km)",
        title="Spherical-vector spread, not parcel distance",
    )
    for ax in axes[1:]:
        ax.legend(fontsize=7)
        ax.grid(alpha=0.2)
    save(fig, "01_existing_paint_budgets")
    rows = read(out / "real/diffusion_12months_metrics.csv")
    days = np.array([float(v["elapsed_days"]) for v in rows])
    heat = np.array([float(v["signed_heat_J"]) for v in rows])
    square = np.array([float(v["volume_weighted_square_norm_K2_m3"]) for v in rows])
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    axes[0, 0].plot(days, (heat / heat[0] - 1))
    axes[0, 0].set(
        xlabel="Days",
        ylabel="Relative signed heat change",
        title="12-month pure diffusion · actual A H volumes",
    )
    axes[0, 1].plot(days, [float(v["peak_K"]) for v in rows], label="Peak K")
    axes[0, 1].plot(days, square / square[0], label="Square norm / initial")
    axes[0, 1].set(
        xlabel="Days",
        ylabel="K or dimensionless ratio",
        title="Dissipation / spreading",
    )
    axes[0, 1].legend()
    axes[0, 2].plot(days, [float(v["absolute_spread_km"]) for v in rows])
    axes[0, 2].set(
        xlabel="Days", ylabel="Spread (km)", title="Positive localized Atlantic anomaly"
    )
    with xr.open_dataset(out / "real/diffusion_12months.nc") as ds:
        for ax, index, title in zip(
            axes[1, :2], [0, -1], ["Initial", "After 12 real-calendar months"]
        ):
            im = map_field(
                ax,
                ds.latitude,
                ds.longitude,
                ds.temperature_anomaly[index],
                cmap="inferno",
                vmin=0,
                vmax=1,
            )
            ax.set(xlim=(-60, -20), ylim=(25, 55), title=title)
        fig.colorbar(
            im, ax=axes[1, :2].tolist(), label="Fixed-layer temperature anomaly (K)"
        )
    d = read(out / "controlled/A1_variable_depth_diffusion.csv")
    axes[1, 2].plot(
        [float(v["seconds"]) for v in d],
        [float(v["left_K"]) for v in d],
        label="V=1 m³",
    )
    axes[1, 2].plot(
        [float(v["seconds"]) for v in d],
        [float(v["right_K"]) for v in d],
        label="V=3 m³",
    )
    axes[1, 2].axhline(
        0.25, ls="--", color="black", label="Analytic equilibrium 0.25 K"
    )
    axes[1, 2].set(
        xlabel="Synthetic seconds",
        ylabel="K",
        title="Variable-depth analytic equilibrium",
    )
    axes[1, 2].legend(fontsize=7)
    save(fig, "02_diffusion_conservation")
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    d = read(out / "controlled/A3_closed_divergent.csv")
    t = np.array([float(v["seconds"]) for v in d])
    e0 = float(d[0]["paired_exact_heat_J"])
    for key, title in [
        ("gradient_alone_heat_J", "Gradient alone, analytic"),
        ("flux_only_heat_J", "Horizontal flux only, analytic"),
        ("paired_exact_heat_J", "Conservative combined, analytic"),
        ("paired_split_heat_J", "Actual CN/ABA paired"),
    ]:
        axes[0, 0].plot(t, [float(v[key]) / e0 for v in d], label=title)
    actual = read(out / "controlled_supplement/closed_divergent_gradient_kernel.csv")
    axes[0, 0].plot(
        [float(v["seconds"]) for v in actual],
        [float(v["gradient_numerical_heat_J"]) / e0 for v in actual],
        ":",
        label="Actual gradient kernel",
    )
    axes[0, 0].set(
        xlabel="Synthetic seconds",
        ylabel="Signed heat / initial",
        title="Closed divergent two-cell transport",
    )
    axes[0, 0].legend(fontsize=7)
    for case, label in [
        ("advection_90days", "Mean advection only"),
        ("paired_90days", "Mean advection + paired exchange"),
    ]:
        rows = read(out / "real" / f"{case}_metrics.csv")
        axes[0, 1].plot(
            [float(v["elapsed_days"]) for v in rows],
            [float(v["signed_heat_J"]) / float(rows[0]["signed_heat_J"]) for v in rows],
            label=label,
        )
    axes[0, 1].set(
        xlabel="Days",
        ylabel="Signed heat / initial",
        title="Same patch, fixed N03 mean circulation",
    )
    axes[0, 1].legend(fontsize=7)
    counter = json.loads(
        (out / "controlled_supplement/CN_large_step_counterexample.json").read_text()
    )
    axes[1, 0].bar(
        np.arange(2) - 0.15, counter["before_K"][0], width=0.3, label="Before"
    )
    axes[1, 0].bar(
        np.arange(2) + 0.15, counter["after_K"][0], width=0.3, label="After CN dt=10 s"
    )
    axes[1, 0].axhline(0, color="black")
    axes[1, 0].set(
        xticks=[0, 1],
        xticklabels=["V=1 m³", "V=3 m³"],
        ylabel="K",
        title="CN conserves heat but need not preserve positivity",
    )
    axes[1, 0].legend(fontsize=7)
    q = json.loads((out / "assessment/real_summary.json").read_text())[-1]
    axes[1, 1].bar(
        ["Net external", "Down at A stages", "Split mismatch"],
        [
            -q["external_export_J"] + q["external_import_J"],
            -q["down_A_diagnostic_J"],
            q["split_quadrature_mismatch_J"],
        ],
    )
    axes[1, 1].set(
        ylabel="Actual heat contribution (J)",
        title="90-day paired: explicit finite-stage accounting",
    )
    axes[1, 1].tick_params(axis="x", rotation=15)
    for ax in axes.flat:
        ax.grid(alpha=0.15)
    save(fig, "03_transport_vertical_verification")
    w = read(out / "coverage/waterfall.csv")
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5), layout="constrained")
    for ax, geometry, region, title in zip(
        axes,
        ["native_0.25", "coarse_0.5_north", "coarse_0.5_south"],
        ["Global"] * 3,
        ["Native 0.25° source to core", "Coarse 0.5° north", "Coarse 0.5° south"],
    ):
        r = [v for v in w if v["geometry"] == geometry and v["region"] == region]
        ax.bar(np.arange(len(r)), [float(v["percent_active_area"]) for v in r])
        ax.axhline(100, color="black", ls="--")
        ax.set(
            xticks=np.arange(len(r)),
            xticklabels=[v["stage"] for v in r],
            ylabel="% of original active area",
            title=title,
        )
        ax.tick_params(axis="x", rotation=70)
        ax.grid(axis="y", alpha=0.2)
    save(fig, "04_coverage_waterfall")
    colors = [
        "#2a9d8f",
        "#bdbdbd",
        "#ffffff",
        "#7b3294",
        "#c2a5cf",
        "#e7d4e8",
        "#4d004b",
        "#b2182b",
        "#ef8a62",
        "#fddbc7",
        "#ffd92f",
        "#4393c3",
        "#2166ac",
        "#92c5de",
        "#053061",
        "#80cdc1",
    ]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(-0.5, 16.5), 16)
    fig = plt.figure(figsize=(15, 10), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    ax = fig.add_subplot(gs[0, :])
    with xr.open_dataset(out / "coverage/native_masks.nc") as ds:
        map_field(ax, ds.latitude, ds.longitude, ds.cause, cmap=cmap, norm=norm)
        ax.set(
            title="Native 0.25° first-failure attribution · individual overlapping masks retained"
        )
    for j, h in enumerate(["north", "south"]):
        ax = fig.add_subplot(gs[1, j])
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_masks.nc") as ds:
            map_field(ax, ds.latitude, ds.longitude, ds.cause, cmap=cmap, norm=norm)
            ax.set(
                title="Actual coarse applied support · " + h,
                ylim=(20, 90) if h == "north" else (-90, -20),
            )
    fig.legend(
        handles=[
            Patch(facecolor=colors[k], label=f"{k}: {v}") for k, v in CAUSES.items()
        ],
        loc="outside lower center",
        ncol=4,
        fontsize=7,
    )
    save(fig, "05_missing_data_causes")
    fig, axes = plt.subplots(2, 2, figsize=(14, 7), layout="constrained")
    face_colors = ListedColormap(
        ["#eeeeee", "#2a9d8f", "#555555", "#ffffff", "#d73027", "#4575b4", "#fee090"]
    )
    face_norm = BoundaryNorm(np.arange(-0.5, 7.5), 7)
    for i, h in enumerate(["north", "south"]):
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_faces.nc") as ds:
            map_field(
                axes[i, 0],
                ds.latitude,
                ds.longitude,
                ds.east_category,
                cmap=face_colors,
                norm=face_norm,
            )
            axes[i, 0].set(
                title=h + " · east-face category (south-face masks also saved)",
                ylim=(20, 90) if h == "north" else (-90, -20),
            )
            f = ds.open_outward_m3_s.values / 1e6
            limit = max(float(np.percentile(abs(f), 99)), 1e-9)
            im = axes[i, 1].scatter(
                (ds.open_face_longitude.values + 180) % 360 - 180,
                ds.open_face_latitude,
                c=f,
                s=3,
                cmap="RdBu_r",
                vmin=-limit,
                vmax=limit,
                rasterized=True,
            )
            axes[i, 1].set(
                title=h + " · actual known open-face transport",
                xlim=(-180, 180),
                ylim=(20, 90) if h == "north" else (-90, -20),
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
            fig.colorbar(
                im,
                ax=axes[i, 1],
                label="Outward positive face transport (Sv)",
                extend="both",
            )
    fig.legend(
        handles=[
            Patch(facecolor=face_colors(k), label=v)
            for k, v in [
                (1, "Known internal"),
                (2, "Classified coastline"),
                (4, "Unknown missing/domain face"),
                (5, "Known open face"),
                (6, "Unapplied/unsupported"),
            ]
        ],
        loc="outside lower center",
        ncol=5,
        fontsize=8,
    )
    save(fig, "06_boundary_faces_transports")
    fig, axes = plt.subplots(2, 2, figsize=(14, 7), layout="constrained")
    cmap = ListedColormap(["#bdbdbd", "#2a9d8f", "#4575b4", "#d73027", "#ffd92f"])
    norm = BoundaryNorm(np.arange(-0.5, 5.5), 5)
    for ax, h in zip(axes[0], ["north", "south"]):
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_masks.nc") as ds:
            field = np.zeros(ds.active.shape, int)
            field[ds.active.values == 1] = 3
            field[ds.known_outer_faces.values == 1] = 4
            field[ds.donor_candidate.values == 1] = 2
            field[ds.core.values == 1] = 1
            map_field(ax, ds.latitude, ds.longitude, field, cmap=cmap, norm=norm)
            ax.set(
                title=h + " · support bounds, no cells activated",
                ylim=(20, 90) if h == "north" else (-90, -20),
            )
    errors = read(out / "gaps/withheld_error.csv")
    for centre in [-40.0, -160.0]:
        rows = [v for v in errors if float(v["centre_longitude"]) == centre]
        width = [float(v["width_degrees"]) for v in rows]
        axes[1, 0].plot(
            width,
            [float(v["affected_velocity_RMS_error_m_s"]) * 100 for v in rows],
            "o-",
            label=str(centre) + "°",
        )
        axes[1, 1].plot(
            width,
            [
                100
                * float(v["horizontal_divergence_RMS_error_m3_s"])
                / float(v["reference_divergence_RMS_m3_s"])
                for v in rows
            ],
            "o-",
            label=str(centre) + "°",
        )
    axes[1, 0].set(
        xlabel="Withheld source square width (degrees)",
        ylabel="Affected velocity RMS error (cm/s)",
        title="Only withheld known offshore MDT",
    )
    axes[1, 1].set(
        xlabel="Withheld source square width (degrees)",
        ylabel="D-error RMS / reference D-RMS (%)",
        title="Smooth height is not a validated volume budget",
    )
    for ax in axes[1]:
        ax.legend()
        ax.grid(alpha=0.2)
    fig.legend(
        handles=[
            Patch(facecolor=cmap(k), label=v)
            for k, v in [
                (0, "Outside temperature domain"),
                (1, "Current core"),
                (2, "Known-data donor bound"),
                (3, "Unknown required outer face"),
                (4, "Outer-face-only optimistic remainder"),
            ]
        ],
        loc="outside lower center",
        ncol=3,
        fontsize=8,
    )
    save(fig, "07_recovery_gap_feasibility")
