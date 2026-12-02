"""Five focused V01-F figure families from saved diagnostics, no viewer assets."""

import csv
import json

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation_consistency import DAY, TERMS, face_midpoints

YEAR = 31557600.0


def run(candidate, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle

    folder = out / "figures"
    folder.mkdir(exist_ok=False)
    plt.rcParams.update({"font.size": 9, "savefig.dpi": 180})
    loaded = {}

    def ds(path):
        if path not in loaded:
            loaded[path] = xr.load_dataset(path)
        return loaded[path]

    def save(fig, name):
        for ext in ["png", "pdf"]:
            fig.savefig(folder / f"{name}.{ext}", bbox_inches="tight")
        plt.close(fig)

    def draw(ax, data, f, **kwargs):
        lon = (data.longitude.values + 180) % 360 - 180
        order = np.argsort(lon)
        im = ax.pcolormesh(
            lon[order],
            data.latitude.values,
            np.asarray(f)[:, order],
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

    terms = TERMS + ["total"]
    labels = [
        "−H div velocity",
        "−H-variation remainder",
        "−div Ekman transport",
        "Total downward exchange",
    ]
    fig, axes = plt.subplots(2, 4, figsize=(19, 9), layout="constrained")
    maximum = []
    for h in ["north", "south"]:
        for route in ["reference", "supplied"]:
            data = ds(out / "analysis" / f"{route}_{h}_coarse_decomposition.nc")
            maximum.extend(
                abs(data.S_total.values[np.isfinite(data.S_total.values)]) * YEAR
            )
    limit = float(np.percentile(maximum, 99))
    for i, route in enumerate(["reference", "supplied"]):
        for j, term in enumerate(terms):
            for h in ["north", "south"]:
                a = ds(candidate / f"Reference_{h}_coarse.nc")
                b = ds(candidate / f"E1_{h}_coarse.nc")
                data = ds(out / "analysis" / f"{route}_{h}_coarse_decomposition.nc")
                common = (a.core.values == 1) & (b.core.values == 1)
                im = draw(
                    axes[i, j],
                    data,
                    np.where(common, data["S_" + term].values * YEAR, np.nan),
                    vmin=-limit,
                    vmax=limit,
                    cmap="RdBu_r",
                )
            axes[i, j].set_title(route + " " + labels[j])
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="m/year, downward-positive; identical Reference/E1 core support; shared p99 display limit",
        extend="both",
    )
    save(fig, "01_physical_exchange_decomposition")

    fig, axes = plt.subplots(2, 4, figsize=(18, 9), layout="constrained")
    for row, (h, s, n, w, e, title) in enumerate(
        [
            ("north", 30, 55, -80, -20, "North Atlantic"),
            ("south", -65, -45, -80, 80, "Southern Ocean"),
        ]
    ):
        a = ds(out / "analysis" / f"reference_{h}_coarse_decomposition.nc")
        b = ds(out / "analysis" / f"supplied_{h}_coarse_decomposition.nc")
        for ax, term, label in zip(axes[row], terms, labels):
            im = draw(
                ax,
                b,
                (b["S_" + term] - a["S_" + term]).values * YEAR,
                vmin=-limit,
                vmax=limit,
                cmap="RdBu_r",
            )
            ax.set(xlim=(w, e), ylim=(s, n), title=title + " CNES−old " + label)
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="m/year on common complete-face support; shared scale",
        extend="both",
    )
    save(fig, "01b_regional_component_differences")

    locations = json.loads((out / "extremes/locations.json").read_text())
    faces = list(csv.DictReader((out / "extremes/face_budgets.csv").open()))
    fig, axes = plt.subplots(4, 3, figsize=(16, 18), layout="constrained")
    for row, location in enumerate(locations):
        label = location["case"]
        data = ds(out / "extremes" / f"{label}_target.nc")
        source = ds(out / "extremes" / f"{label}_source.nc")
        lon = (data.longitude.values + 180) % 360 - 180
        im = axes[row, 0].pcolormesh(
            lon,
            data.latitude,
            data.H,
            cmap="viridis",
            shading="nearest",
            rasterized=True,
        )
        if "u_geo" in data:
            axes[row, 0].quiver(
                lon[::2],
                data.latitude.values[::2],
                data.u_geo.values[::2, ::2],
                data.v_geo.values[::2, ::2],
                scale=3,
            )
        else:
            axes[row, 0].quiver(
                source.longitude.values[::4],
                source.latitude.values[::4],
                source.u.values[::4, ::4],
                source.v.values[::4, ::4],
                scale=3,
            )
        ocean = (
            data.ocean.values == 1
            if "ocean" in data
            else data.ocean_fraction.values > 0
        )
        axes[row, 0].contour(
            lon, data.latitude, ocean, levels=[0.5], colors="black", linewidths=0.8
        )
        axes[row, 0].scatter(
            [location["longitude"]], [location["latitude"]], marker="x", c="red"
        )
        axes[row, 0].set(
            xlim=(location["longitude"] - 2, location["longitude"] + 2),
            ylim=(location["latitude"] - 2, location["latitude"] + 2),
            title=label + " H and velocity; black represented coast",
        )
        fig.colorbar(im, ax=axes[row, 0], label="H (m)")
        axes[row, 1].bar(
            np.arange(4), [location["D_" + t + "_m3_s"] / 1e3 for t in terms]
        )
        axes[row, 1].axhline(0, color="black", lw=0.5)
        axes[row, 1].set(
            xticks=np.arange(4),
            xticklabels=["H div v", "H remainder", "Ekman", "Total"],
            ylabel="10³ m³/s outward",
            title="Exact signed decomposition; τ="
            + (
                "∞" if location["tau_days"] is None else f"{location['tau_days']:.3f} d"
            ),
        )
        ax = axes[row, 2]
        ax.add_patch(
            Rectangle((-0.4, -0.4), 0.8, 0.8, facecolor="#dcecf8", edgecolor="black")
        )
        ax.text(
            0,
            0,
            f"D = {location['D_total_m3_s'] / 1e3:.2f}\n10³ m³/s",
            ha="center",
            va="center",
        )
        for face in [f for f in faces if f["case"] == label]:
            direction = face["direction"]
            pos = {
                "east": (0.7, 0),
                "west": (-0.7, 0),
                "north": (0, 0.7),
                "south": (0, -0.7),
            }[direction]
            f = float(face["outward_m3_s"]) if face["outward_m3_s"] else np.nan
            text = "unknown" if not np.isfinite(f) else f"{f / 1e3:+.2f}"
            ax.text(
                *pos,
                text
                + "\n"
                + (
                    "land: zero"
                    if "land" in face["category"]
                    else "open"
                    if "open" in face["category"]
                    else "wet face"
                ),
                ha="center",
                va="center",
                fontsize=8,
            )
            if np.isfinite(f) and f != 0:
                start = (pos[0] * 0.5, pos[1] * 0.5)
                end = (pos[0] * 0.75, pos[1] * 0.75)
                if f < 0:
                    start, end = end, start
                ax.annotate(
                    "",
                    xy=end,
                    xytext=start,
                    arrowprops={"arrowstyle": "->", "color": "#155a90"},
                )
        ax.set(xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), title="Actual face budget, 10³ m³/s")
        ax.axis("off")
    save(fig, "02_extreme_cells_coastal_budgets")

    fig, axes = plt.subplots(4, 3, figsize=(15, 16), layout="constrained")
    for row, location in enumerate(locations):
        source = ds(out / "extremes" / f"{location['case']}_source.nc")
        im = axes[row, 0].pcolormesh(
            source.longitude,
            source.latitude,
            source.mdt,
            cmap="viridis",
            shading="nearest",
        )
        fig.colorbar(im, ax=axes[row, 0], label="MDT (m)")
        for ax, u, v, title in [
            (axes[row, 1], source.u, source.v, "Supplied"),
            (
                axes[row, 2],
                source.u_reconstructed,
                source.v_reconstructed,
                "Reconstructed",
            ),
        ]:
            im = ax.pcolormesh(
                source.longitude,
                source.latitude,
                np.hypot(u, v),
                cmap="magma",
                vmin=0,
                vmax=1.8,
                shading="nearest",
            )
            ax.quiver(
                source.longitude.values[::4],
                source.latitude.values[::4],
                u.values[::4, ::4],
                v.values[::4, ::4],
                scale=4,
            )
            ax.set_title(location["case"] + " " + title)
        fig.colorbar(
            im,
            ax=axes[row, 1:].tolist(),
            label="Speed (m/s); common scale",
            extend="max",
        )
    save(fig, "02b_raw_source_and_derivative_routes")

    fig, axes = plt.subplots(2, 3, figsize=(16, 9), layout="constrained")
    for row, route in enumerate(["reference", "supplied"]):
        for h in ["north", "south"]:
            data = ds(out / "analysis" / f"{route}_{h}_coarse_decomposition.nc")
            for col, key in enumerate(
                ["native_gross_up", "coarse_net_up", "cancelled_up_down"]
            ):
                im = draw(
                    axes[row, col],
                    data,
                    data[key].values / data.area.values * YEAR
                    if "area" in data
                    else data[key].values
                    / ds(
                        candidate
                        / f"{'Reference' if route == 'reference' else 'E3'}_{h}_coarse.nc"
                    ).area.values
                    * YEAR,
                    vmin=0,
                    vmax=1500,
                    cmap="magma",
                )
                axes[row, col].set_title(route + " " + key.replace("_", " "))
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="m/year equivalent over same complete-child footprint; display limit 1500",
        extend="max",
    )
    save(fig, "03_native_gross_coarse_net_cancellation")

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), layout="constrained")
    for row, (h, s, n, w, e, title) in enumerate(
        [
            ("north", 30, 65, -80, 0, "North Atlantic"),
            ("south", -65, -45, -80, 80, "Southern Ocean"),
        ]
    ):
        for ax, res in zip(axes[row], ["native", "coarse"]):
            data = ds(out / "analysis" / f"supplied_{h}_{res}_decomposition.nc")
            im = draw(
                ax,
                data,
                data.S_total.values * YEAR,
                vmin=-3000,
                vmax=3000,
                cmap="RdBu_r",
            )
            ax.set(
                xlim=(w, e), ylim=(s, n), title=title + " " + res + " signed exchange"
            )
    fig.colorbar(
        im,
        ax=axes.ravel().tolist(),
        label="m/year downward-positive; common display range",
        extend="both",
    )
    save(fig, "03b_alternating_signed_exchange")

    fig, axes = plt.subplots(1, 3, figsize=(18, 5), layout="constrained")
    for ax, bounds, title in zip(
        axes,
        [(-180, 180, -90, 90), (-115, -60, 65, 85), (-90, -25, -80, -50)],
        ["Global E1→E3", "Canadian Arctic", "Antarctic coastal"],
    ):
        for h in ["north", "south"]:
            a = ds(candidate / f"E1_{h}_coarse.nc")
            b = ds(candidate / f"E3_{h}_coarse.nc")
            draw(
                ax,
                a,
                np.where(
                    a.active == 1, (b.core.values == 1) & (a.core.values != 1), np.nan
                ),
                vmin=0,
                vmax=1,
                cmap="Greys",
            )
            trans = ds(out / "analysis" / f"E1_to_E3_{h}_transitions.nc")
            for axis in ["east", "south"]:
                data = {
                    "latitude": a.latitude.values,
                    "longitude": a.longitude.values,
                    "active": a.active.values,
                }
                yy, xx = face_midpoints(data, axis)
                for key, color in [
                    ("open_to_internal", "#17894d"),
                    ("known_unapplied_to_open", "#d66a14"),
                    ("unknown_to_open", "#b93368"),
                ]:
                    use = trans[axis + "_" + key].values == 1
                    ax.scatter(
                        (xx[use] + 180) % 360 - 180,
                        yy[use],
                        s=1,
                        c=color,
                        rasterized=True,
                    )
        w, e, s, n = bounds
        ax.set(xlim=(w, e), ylim=(s, n), title=title)
    fig.legend(
        handles=[
            Patch(color="#17894d", label="Open becomes internal"),
            Patch(
                color="#d66a14", label="New outer boundary, previously known unapplied"
            ),
            Patch(
                color="#b93368", label="New boundary, previously unknown source face"
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.07),
        ncol=3,
    )
    save(fig, "04_expanded_support_boundary_transitions")

    short = json.loads((out / "analysis/short_timescales.json").read_text())
    graphs = json.loads((out / "analysis/graph_audits.json").read_text())
    coastal = json.loads((out / "analysis/coastal_populations.json").read_text())
    fig, axes = plt.subplots(2, 3, figsize=(17, 10), layout="constrained")
    for name in ["E1", "E3"]:
        tau = []
        areas = []
        up = []
        for h in ["north", "south"]:
            data = ds(candidate / f"{name}_{h}_coarse.nc")
            use = (data.core.values == 1) & (data["lambda"].values > 0)
            tau.extend(1 / data["lambda"].values[use] / DAY)
            areas.extend(data.area.values[use])
            up.extend(data.up_m3_s.values[use])
        tau, areas, up = map(np.asarray, [tau, areas, up])
        order = np.argsort(tau)
        axes[0, 0].plot(
            tau[order],
            np.cumsum(areas[order]) / areas.sum(),
            label=name + " positive-rate area",
        )
        axes[0, 0].plot(
            tau[order],
            np.cumsum(up[order]) / up.sum(),
            "--",
            label=name + " upward transport",
        )
        rows = [r for r in short if r["configuration"] == name]
        for i, t in enumerate([3, 7, 30, 90]):
            selected = [r for r in rows if r["threshold_days"] == t]
            totalup = (
                sum(
                    float(ds(candidate / f"{name}_{h}_coarse.nc").up_m3_s.sum())
                    for h in ["north", "south"]
                )
                / 1e6
            )
            axes[0, 1].plot(
                [i],
                [100 * sum(r["up_Sv"] for r in selected) / totalup],
                "o",
                label=name if i == 0 else None,
            )
    axes[0, 0].set(
        xscale="log",
        xlim=(0.5, 10000),
        ylim=(0, 1),
        xlabel="Positive obduction τ (days)",
        ylabel="Cumulative fraction",
        title="Area and upward transport have different distributions",
    )
    axes[0, 0].legend(fontsize=7)
    axes[0, 1].set(
        xticks=range(4),
        xticklabels=["<3", "<7", "<30", "<90"],
        xlabel="τ threshold (days)",
        ylabel="% total upward transport",
        title="Short-timescale contribution",
    )
    axes[0, 1].legend()
    names = ["reference", "supplied", "reconstructed"]
    x = np.arange(3)
    for i, pop in enumerate(["land_adjacent", "safe_interior"]):
        vals = []
        for name in names:
            rr = [
                r
                for r in coastal
                if r["route"] == name
                and r["region"] == "Global"
                and r["population"] == pop
                and r["exchange"]["cells"] > 0
            ]
            area = sum(r["exchange"]["area_m2"] for r in rr)
            vals.append(
                np.sqrt(
                    sum(
                        r["exchange"]["total"]["rms"] ** 2 * r["exchange"]["area_m2"]
                        for r in rr
                    )
                    / area
                )
                * YEAR
            )
        axes[0, 2].bar(x + (i - 0.5) * 0.3, vals, 0.3, label=pop)
    axes[0, 2].set(
        xticks=x,
        xticklabels=names,
        ylabel="S_u RMS (m/year)",
        title="Different declared coast/interior populations",
    )
    axes[0, 2].legend()
    z = np.linspace(0, 5, 300)
    axes[1, 0].plot(z, (1 - z / 2) / (1 + z / 2))
    axes[1, 0].axhline(0, color="black", lw=0.5)
    axes[1, 0].axvline(2, color="red", ls="--")
    axes[1, 0].set(
        xlabel="dt λ",
        ylabel="Scalar CN amplification",
        title="Local relaxation concern, not coupled eigenmodes",
    )
    keys = list(graphs)
    axes[1, 1].bar(
        range(len(keys)),
        [graphs[k]["maximum_cfl_substeps_per_1_5_day_A_stage"] for k in keys],
    )
    axes[1, 1].set(
        xticks=range(len(keys)),
        xticklabels=keys,
        ylabel="Substeps per A half-stage",
        title="CFL 0.25 at maximum three-day coupling",
    )
    axes[1, 1].tick_params(axis="x", rotation=50)
    for h in ["north", "south"]:
        data = ds(candidate / f"E3_{h}_coarse.nc")
        risk = ds(out / "analysis" / f"E3_{h}_risk.nc")
        im = draw(axes[1, 2], risk, risk.dt_lambda.values, vmin=0, vmax=3, cmap="magma")
    axes[1, 2].set_title("E3 three-day local dt λ; one northern cell >2")
    fig.colorbar(im, ax=axes[1, 2], label="dimensionless")
    save(fig, "05_physical_numerical_risk_summary")
    for data in loaded.values():
        data.close()
    return folder


def remapping_figure(out):
    """One bounded preparation sensitivity, within figure family three."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    target = out / "figures/03c_bounded_footprint_sensitivity.png"
    if target.exists():
        raise FileExistsError(target)
    cases = [
        ("north", "Canadian_Arctic", 78.0, -90.5),
        ("north", "Gulf_Stream", 36.125, -73.875),
        ("south", "Antarctic_coast", -76.25, -52.5),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    for ax, (h, name, lat, lon) in zip(axes, cases):
        with xr.open_dataset(
            out / "supplement" / f"{h}_{name}_footprint_sensitivity.nc"
        ) as ds:
            yy, xx = np.meshgrid(
                ds.latitude.values,
                (ds.longitude.values + 180) % 360 - 180,
                indexing="ij",
            )
            use = (abs(yy - lat) <= 1) & (abs(xx - lon) <= 1)
            change = np.where(use, ds.D_footprint - ds.D_point, np.nan)
            im = ax.pcolormesh(
                (ds.longitude.values + 180) % 360 - 180,
                ds.latitude,
                change,
                cmap="RdBu_r",
                vmin=-250,
                vmax=250,
                shading="nearest",
            )
            ax.set(
                xlim=(lon - 1, lon + 1),
                ylim=(lat - 1, lat + 1),
                title=name.replace("_", " "),
                xlabel="Longitude (°E)",
                ylabel="Latitude (°N)",
            )
    fig.colorbar(
        im,
        ax=axes.tolist(),
        label="Footprint−point native D (m³/s); same strict support and H",
        extend="both",
    )
    for ext in ["png", "pdf"]:
        fig.savefig(
            out / "figures" / f"03c_bounded_footprint_sensitivity.{ext}",
            bbox_inches="tight",
            dpi=180,
        )
    plt.close(fig)
