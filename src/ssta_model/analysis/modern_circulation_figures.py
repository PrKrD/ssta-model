"""Six focused V01-E figure families from saved offline products only."""

import json

import numpy as np
import xarray as xr

from ssta_model.analysis.modern_circulation import YEAR


def run(candidate, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, LogNorm
    from matplotlib.patches import Patch

    folder = out / "figures"
    folder.mkdir(exist_ok=False)
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 180})
    data = {
        (name, h): xr.load_dataset(candidate / f"{name}_{h}_coarse.nc")
        for name in ["Reference", "E1", "E2", "E3"]
        for h in ["north", "south"]
    }
    native = {
        (name, h): xr.load_dataset(candidate / f"{name}_{h}_native.nc")
        for name in ["reference", "supplied"]
        for h in ["north", "south"]
    }
    summary = json.loads((out / "summary.json").read_text())

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(folder / f"{name}.{ext}", bbox_inches="tight")
        plt.close(fig)

    def draw(ax, ds, field, **kwargs):
        lon = (ds.longitude.values + 180) % 360 - 180
        order = np.argsort(lon)
        im = ax.pcolormesh(
            lon[order],
            ds.latitude.values,
            np.asarray(field)[:, order],
            shading="nearest",
            rasterized=True,
            **kwargs,
        )
        ax.set(
            xlim=(-180, 180),
            ylim=(-90, 90),
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        ax.set_facecolor("#d5d5d5")
        return im

    def draw_field(ax, name, field, **kwargs):
        for h in ["north", "south"]:
            ds = data[name, h]
            f = field(ds) if callable(field) else ds[field].values
            im = draw(ax, ds, f, **kwargs)
        return im

    fig, axes = plt.subplots(2, 2, figsize=(14, 8), layout="constrained")
    for ax, name in zip(axes[0], ["Reference", "E1"]):
        im = draw_field(
            ax,
            name,
            lambda d: np.where(d.active == 1, d.all_child_vector, np.nan),
            vmin=0,
            vmax=1,
            cmap="viridis",
        )
        ax.set_title(name + " complete-vector children (0/1); grey inactive")
    fig.colorbar(im, ax=axes[0].tolist(), label="Availability (0 missing, 1 available)")
    for ax, h in zip(axes[1], ["north", "south"]):
        x = np.arange(4)
        ax.bar(
            x,
            [
                summary[n + " " + h]["percent_active_area"]
                for n in ["Reference", "E1", "E2", "E3"]
            ],
        )
        ax.set(
            xticks=x,
            xticklabels=["Reference", "E1", "E2", "E3"],
            ylabel="% original active ocean area",
            ylim=(0, 100),
            title=h + " existing versus relaxed eligibility",
        )
    save(fig, "01_source_availability_coverage")

    fig, axes = plt.subplots(1, 2, figsize=(14, 5), layout="constrained")
    colors = ["#d5d5d5", "#4d8b78", "#1886cf", "#e77831", "#f4d9da", "#b6a41d"]
    for ax, policy in zip(axes, ["existing", "relaxed"]):
        for h in ["north", "south"]:
            with xr.open_dataset(candidate / f"coverage_change_{policy}_{h}.nc") as ds:
                draw(
                    ax,
                    ds,
                    ds.coverage_category.values,
                    cmap=ListedColormap(colors),
                    vmin=-0.5,
                    vmax=5.5,
                )
        ax.set_title(policy + " support; no cells activated")
    fig.legend(
        handles=[
            Patch(color=c, label=label)
            for c, label in zip(
                colors,
                [
                    "Inactive",
                    "Both",
                    "CNES only",
                    "Maximenko only",
                    "Neither",
                    "Additional relaxed CNES",
                ],
            )
        ],
        loc="lower center",
        ncol=6,
        bbox_to_anchor=(0.5, -0.06),
    )
    save(fig, "02_recovered_lost_remaining")

    speed = []
    for ds in native.values():
        speed.extend(
            np.hypot(ds.u_geo.values, ds.v_geo.values)[ds.active.values == 1].ravel()
        )
    vmax = float(np.nanpercentile(speed, 99))
    fig, axes = plt.subplots(1, 3, figsize=(17, 5), layout="constrained")
    for ax, name in zip(axes[:2], ["reference", "supplied"]):
        for h in ["north", "south"]:
            ds = native[name, h]
            im = draw(
                ax,
                ds,
                np.where(ds.active == 1, np.hypot(ds.u_geo, ds.v_geo), np.nan),
                vmin=0,
                vmax=vmax,
                cmap="viridis",
            )
        ax.set_title(name + " geostrophic speed")
    fig.colorbar(
        im, ax=axes[:2].tolist(), label="m/s (shared p99 colour limit)", extend="max"
    )
    for h in ["north", "south"]:
        a, b = native["reference", h], native["supplied", h]
        im = draw(
            axes[2],
            a,
            np.where(
                a.active == 1, np.hypot(b.u_geo - a.u_geo, b.v_geo - a.v_geo), np.nan
            ),
            vmin=0,
            vmax=vmax,
            cmap="magma",
        )
    axes[2].set_title("Vector difference on common support")
    fig.colorbar(im, ax=axes[2], label="m/s", extend="max")
    save(fig, "03_mean_currents")

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), layout="constrained")
    for row, (s, n, w, e, label) in enumerate(
        [(30, 45, -80, -40, "Gulf Stream"), (25, 45, 125, 170, "Kuroshio")]
    ):
        for ax, name in zip(axes[row], ["reference", "supplied", "difference"]):
            a, b = native["reference", "north"], native["supplied", "north"]
            u, v = (
                (a.u_geo.values, a.v_geo.values)
                if name == "reference"
                else (b.u_geo.values, b.v_geo.values)
                if name == "supplied"
                else (b.u_geo.values - a.u_geo.values, b.v_geo.values - a.v_geo.values)
            )
            im = draw(
                ax,
                a,
                np.where(a.active == 1, np.hypot(u, v), np.nan),
                vmin=0,
                vmax=vmax,
                cmap="viridis",
            )
            lon = (a.longitude.values + 180) % 360 - 180
            order = np.argsort(lon)
            ax.quiver(
                lon[order][::8],
                a.latitude.values[::8],
                u[::8][:, order][:, ::8],
                v[::8][:, order][:, ::8],
                scale=4,
            )
            ax.set(xlim=(w, e), ylim=(s, n), title=label + " " + name)
    fig.colorbar(
        im, ax=axes.ravel().tolist(), label="m/s; arrows earth-relative", extend="max"
    )
    save(fig, "03b_strong_current_detail")

    su = np.concatenate(
        [abs(ds.S_u.values[np.isfinite(ds.S_u.values)]) * YEAR for ds in data.values()]
    )
    vmax = float(np.percentile(su, 99))
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), layout="constrained")
    for j, name in enumerate(["Reference", "E1"]):
        im = draw_field(
            axes[0, j],
            name,
            lambda d: d.S_u.values * YEAR,
            vmin=-vmax,
            vmax=vmax,
            cmap="RdBu_r",
        )
        axes[0, j].set_title(name + " coarse net S_u, downward-positive")

        def tau(d):
            result = np.full(d["lambda"].shape, np.nan)
            np.divide(
                1 / 86400, d["lambda"].values, out=result, where=d["lambda"].values > 0
            )
            return result

        tm = draw_field(axes[1, j], name, tau, norm=LogNorm(1, 10000), cmap="viridis")
        axes[1, j].set_title(name + " positive-obduction timescale; zero rate blank")
    fig.colorbar(
        im, ax=axes[0].tolist(), label="m/year (shared p99 colour limit)", extend="both"
    )
    fig.colorbar(
        tm, ax=axes[1].tolist(), label="days (1–10,000 display range)", extend="both"
    )
    save(fig, "04_vertical_exchange_timescales")

    fig, axes = plt.subplots(2, 4, figsize=(19, 9), layout="constrained")
    for j, name in enumerate(["Reference", "E1", "E2", "E3"]):
        im = draw_field(
            axes[1, j],
            name,
            "distance_to_open_face_km",
            vmin=0,
            vmax=500,
            cmap="viridis",
        )
        for h in ["north", "south"]:
            with xr.open_dataset(candidate / f"{name}_{h}_open_faces.nc") as f:
                axes[0, j].scatter(
                    (f.open_face_longitude.values + 180) % 360 - 180,
                    f.open_face_latitude.values,
                    c=f.open_outward_m3_s.values / 1e6,
                    s=2,
                    cmap="RdBu_r",
                    vmin=-1,
                    vmax=1,
                    rasterized=True,
                )
        axes[0, j].set(
            xlim=(-180, 180),
            ylim=(-90, 90),
            title=name + " nonzero open faces",
            xlabel="Longitude (°E)",
            ylabel="Latitude (°N)",
        )
        axes[1, j].set_title(name + " nearest open-face midpoint")
    fig.colorbar(
        im,
        ax=axes[1].tolist(),
        label="Geometrical distance (km); not dynamical influence",
        extend="max",
    )
    fig.colorbar(
        plt.cm.ScalarMappable(norm=plt.Normalize(-1, 1), cmap="RdBu_r"),
        ax=axes[0].tolist(),
        label="Outward Sv per face; ±1 display range",
        extend="both",
    )
    save(fig, "05_open_boundaries_distance")

    rows = json.loads((out / "physical_diagnostics.json").read_text())
    regions = [
        "North Atlantic",
        "North Pacific",
        "South Atlantic",
        "Southern Indian Ocean",
        "Mediterranean",
        "Black Sea",
        "Nordic Seas",
        "Arctic edge",
        "Antarctic edge",
    ]
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), layout="constrained")
    x = np.arange(len(regions))
    for offset, name in enumerate(["Reference", "E1", "E2", "E3"]):
        values = []
        for region in regions:
            selected = [
                r
                for r in rows
                if r["configuration"].startswith(name + " ")
                and r["region"] == region
                and "percent_active_area" in r
                and r["percent_active_area"] is not None
            ]
            # Established boxes belong to one hemisphere except Antarctic/Arctic;
            # weight by explicit supported area / reported percentage denominator.
            area = sum(r.get("area_m2", 0) for r in selected)
            denom = sum(
                r["area_m2"] / (r["percent_active_area"] / 100)
                for r in selected
                if r.get("area_m2", 0) > 0 and r["percent_active_area"] > 0
            )
            values.append(100 * area / denom if denom else 0)
        axes[0].bar(x + (offset - 1.5) * 0.2, values, width=0.2, label=name)
    axes[0].set(
        xticks=x,
        xticklabels=regions,
        ylabel="% original active region area",
        ylim=(0, 100),
        title="Offline regional coverage",
    )
    axes[0].tick_params(axis="x", rotation=65)
    axes[0].legend()
    labels = ["Reference", "E1", "E2", "E3"]
    up = []
    down = []
    for name in labels:
        selected = [
            r
            for r in rows
            if r["configuration"].startswith(name + " ") and r["region"] == "Global"
        ]
        up.append(sum(r["up_Sv"] for r in selected))
        down.append(sum(r["down_Sv"] for r in selected))
    axes[1].bar(np.arange(4) - 0.18, up, 0.36, label="Upward")
    axes[1].bar(np.arange(4) + 0.18, down, 0.36, label="Downward")
    axes[1].set(
        xticks=np.arange(4),
        xticklabels=labels,
        ylabel="Sv",
        title="Total coarse net-per-cell exchange; different support",
    )
    axes[1].legend()
    save(fig, "06_regional_coverage_transport")
    for ds in [*data.values(), *native.values()]:
        ds.close()
    return folder


def details(candidate, out):
    """Waterfall and regional boundaries within the existing six figure families."""
    import csv

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = out / "figures"
    rows = list(csv.DictReader((out / "coverage.csv").open()))
    stages = ["active", "geo_available", "vector", "faces", "core"]
    labels = [
        "Active",
        "Geostrophic vector",
        "Total vector",
        "Native faces",
        "Native core",
    ]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    for ax, h in zip(axes, ["north", "south"]):
        for route in ["reference", "supplied", "reconstructed"]:
            values = [
                float(
                    next(
                        r["percent_active_area"]
                        for r in rows
                        if r["geometry"] == route + " " + h + " native"
                        and r["region"] == "Global"
                        and r["stage"] == s
                    )
                )
                for s in stages
            ]
            ax.plot(np.arange(len(stages)), values, "o-", label=route)
        ax.set(
            xticks=np.arange(len(stages)),
            xticklabels=labels,
            ylim=(0, 100),
            ylabel="% original active hemisphere area",
            title=h + " native sequential support waterfall",
        )
        ax.tick_params(axis="x", rotation=30)
        ax.legend()
    for ext in ["png", "pdf"]:
        fig.savefig(
            folder / f"01b_support_waterfall.{ext}", bbox_inches="tight", dpi=180
        )
    plt.close(fig)
    regions = [
        (30, 45, -80, -40, "Gulf Stream"),
        (65, 85, -110, -40, "Canadian Arctic"),
        (-70, -50, -90, -25, "Southern Ocean"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), layout="constrained")
    for row, name in enumerate(["Reference", "E1"]):
        for ax, (s, n, w, e, label) in zip(axes[row], regions):
            h = "north" if n > 0 else "south"
            with (
                xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds,
                xr.open_dataset(candidate / f"{name}_{h}_open_faces.nc") as ff,
            ):
                lon = (ds.longitude.values + 180) % 360 - 180
                order = np.argsort(lon)
                ax.pcolormesh(
                    lon[order],
                    ds.latitude.values,
                    np.where(
                        ds.active.values[:, order] == 1,
                        ds.core.values[:, order],
                        np.nan,
                    ),
                    vmin=0,
                    vmax=1,
                    cmap="Greys",
                    shading="nearest",
                    rasterized=True,
                )
                im = ax.scatter(
                    (ff.open_face_longitude.values + 180) % 360 - 180,
                    ff.open_face_latitude.values,
                    c=ff.open_outward_m3_s.values / 1e6,
                    s=5,
                    cmap="RdBu_r",
                    vmin=-1,
                    vmax=1,
                    rasterized=True,
                )
                ax.set(
                    xlim=(w, e),
                    ylim=(s, n),
                    title=name + " " + label,
                    xlabel="Longitude (°E)",
                    ylabel="Latitude (°N)",
                )
                ax.set_facecolor("#d5d5d5")
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="Outward Sv per nonzero open face; black supported, white active unsupported",
        extend="both",
    )
    for ext in ["png", "pdf"]:
        fig.savefig(
            folder / f"05b_regional_boundaries.{ext}", bbox_inches="tight", dpi=180
        )
    plt.close(fig)
