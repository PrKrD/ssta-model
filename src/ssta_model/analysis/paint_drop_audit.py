"""Read-only regional transport interpretation, independent of scientific evolution."""

import csv
import json
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import distance_transform_cdt
from scipy.spatial import cKDTree

from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import prepare_cache
from ssta_model.data.wind_stress import prepare_faces
from ssta_model.paint_drop import REGIONS, load_inputs, snapshot_times
from ssta_model.paths import resolve_path
from ssta_model.physics.masked_advection import MaskedMUSCL
from ssta_model.pinned_experiments import verify_pinned

RADIUS_KM = 6371.0
THRESHOLDS = (0.5, 0.1, 0.01, 0.001)


def xyz(latitude, longitude):
    latitude, longitude = np.broadcast_arrays(
        np.deg2rad(latitude), np.deg2rad(longitude)
    )
    return np.stack(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ],
        axis=-1,
    )


def great_circle(a, b):
    return float(
        2 * RADIUS_KM * np.arcsin(np.clip(np.linalg.norm(np.asarray(a) - b) / 2, 0, 1))
    )


def centroid(field, weights, latitude, longitude):
    """Positive-anomaly weighted spherical-vector mean; never average wrapped longitude."""
    vectors = xyz(latitude[:, None], longitude[None, :])
    weight = np.where(
        np.isfinite(field) & np.isfinite(weights), np.maximum(field, 0) * weights, 0
    )
    total = float(weight.sum())
    if total <= 0:
        return {
            "latitude": None,
            "longitude": None,
            "spread_km": None,
            "resultant_fraction": 0.0,
            "positive_weight": total,
        }
    vector = np.sum(vectors * weight[..., None], axis=(0, 1)) / total
    fraction = float(np.linalg.norm(vector))
    if fraction < 1e-6:
        return {
            "latitude": None,
            "longitude": None,
            "spread_km": None,
            "resultant_fraction": fraction,
            "positive_weight": total,
        }
    direction = vector / fraction
    distance = (
        2
        * RADIUS_KM
        * np.arcsin(np.clip(np.linalg.norm(vectors - direction, axis=-1) / 2, 0, 1))
    )
    return {
        "latitude": float(
            np.rad2deg(np.arctan2(direction[2], np.hypot(*direction[:2])))
        ),
        "longitude": float(np.rad2deg(np.arctan2(direction[1], direction[0]))),
        "spread_km": float(np.sqrt(np.sum(weight * distance**2) / total)),
        "resultant_fraction": fraction,
        "positive_weight": total,
    }


def periodic_grid_distance(target):
    """Periodic Manhattan index distance, not an along-current or wet-path distance."""
    if not target.any():
        return np.full(target.shape, np.inf)
    width = target.shape[1]
    return distance_transform_cdt(~np.tile(target, (1, 3)), metric="taxicab")[
        :, width : 2 * width
    ]


def nearest_km(points, targets):
    if not len(targets):
        return np.full(points.shape[:-1], np.inf)
    chord = cKDTree(targets).query(points.reshape(-1, 3))[0].reshape(points.shape[:-1])
    return 2 * RADIUS_KM * np.arcsin(np.clip(chord / 2, 0, 1))


def boundary_distances(root, data):
    """Separate real source-classified land from open support/domain fringes."""
    g = MaskedMUSCL(
        data["area"] * data["H"],
        data["core"],
        data["east"],
        data["south"],
        connectivity=data["connectivity"],
    )
    shape = data["core"].shape
    boundary = np.zeros(shape, bool)
    boundary.ravel()[g.active[g.open_cell]] = True
    nl, nr = g.native_left[g.open], g.native_right[g.open]
    row_l, col_l = np.unravel_index(nl, shape)
    row_r, col_r = np.unravel_index(nr, shape)
    face_lat = (data["latitude"][row_l] + data["latitude"][row_r]) / 2
    lon_l, lon_r = data["longitude"][col_l], data["longitude"][col_r]
    face_lon = lon_l + ((lon_r - lon_l + 180) % 360 - 180) / 2
    outside = np.where(g.has_left[g.open], nr, nl)
    if np.any(data["ocean_fraction"].ravel()[outside] == 0):
        raise ValueError("Nonzero open flux into classified land")
    outside_lat = data["latitude"][np.unravel_index(outside, shape)[0]]
    domain = np.abs(outside_lat) <= np.min(abs(data["latitude"])) + 0.5 + 1e-8
    inactive = ~data["active"].ravel()[outside] & ~domain
    source = ~domain & ~inactive
    points = xyz(data["latitude"][:, None], data["longitude"][None, :])
    faces = xyz(face_lat, face_lon)
    with xr.open_dataset(
        resolve_path(root, "data/processed/era5_ocean_mask.nc")
    ) as mask:
        land = mask.ocean.values == 0
        native = xyz(mask.latitude.values[:, None], mask.longitude.values[None, :])[
            land
        ]
    coastal = data["ocean_fraction"] < 1 - 1e-12
    return {
        "open_face_km": nearest_km(points, faces),
        "support_face_km": nearest_km(points, faces[source]),
        "domain_face_km": nearest_km(points, faces[domain]),
        "land_centre_km": nearest_km(points, native),
        "open_grid_cells": periodic_grid_distance(boundary),
        "coastal_grid_cells": periodic_grid_distance(coastal),
        "boundary_cells": boundary,
    }, {
        "open_faces": int(g.open.sum()),
        "support_or_stencil_fringe_faces": int(source.sum()),
        "artificial_extratropical_fringe_faces": int(domain.sum()),
        "inactive_ocean_fringe_faces": int(inactive.sum()),
        "known_zero_land_faces": "Physical land faces are impermeable and omitted from the nonzero transport graph",
        "km_definition": "Great-circle distance to coarse open-face midpoints; land distance to native ERA5 classified-land centres (shoreline uncertain within a source cell)",
        "grid_definition": "Periodic cardinal Manhattan index distance to boundary-adjacent core cells/coarse blocks containing land; not a wet-path distance",
        "radius_km": RADIUS_KM,
    }


def minimum(values, mask):
    finite = values[mask & np.isfinite(values)]
    return float(finite.min()) if finite.size else None


def audit(root, region="atlantic"):
    root = Path(root).resolve()
    source = root / f"runs/pinned_experiments/{region}_paint_drop"
    # Always verify original evidence before opening any saved scientific state.
    verify_pinned(source / "variable")
    integrity_before = checksum(source / "integrity.json")
    saved = json.loads((source / "diagnostics.json").read_text())
    cache, base, _ = prepare_cache(root)
    wind_path, wind_manifest = prepare_faces(root, cache, base["identity"])
    data, wind, _, pc = load_inputs(
        root, REGIONS[region]["hemisphere"], cache, wind_path
    )
    if (
        base["identity"] != saved["static_identity"]
        or wind_manifest["identity"] != saved["pc_ekman_identity"]
        or pc["source_sha256"] != saved["pc_calendar"]["source_sha256"]
    ):
        raise ValueError(
            "Prepared inputs do not match the saved experiment's source identity"
        )
    for name, digest in saved["sources"]["code_sha256"].items():
        if "/physics/" in name or name.endswith("data/wind_stress.py"):
            if checksum(resolve_path(root, name)) != digest:
                raise ValueError("Scientific kernel differs from saved run")
    distances, boundary = boundary_distances(root, data)
    with np.load(source / "variable/states.npz") as archive:
        states = archive["anomaly"]
        times = archive["timestamps"]
        for name in ("latitude", "longitude", "core", "active"):
            np.testing.assert_array_equal(archive[name], data[name])
    np.testing.assert_array_equal(times, snapshot_times())
    if states.shape != (len(times), *data["H"].shape):
        raise ValueError("Saved solver cube shape differs")
    selected = np.array(saved["initial_square"]["cells_row_column"])
    patch = np.zeros(data["H"].shape, bool)
    patch[selected[:, 0], selected[:, 1]] = True
    np.testing.assert_array_equal(
        states[0][data["active"]], patch[data["active"]].astype(float)
    )
    if (
        not np.all(data["core"][patch])
        or not np.isnan(states[:, ~data["active"]]).all()
    ):
        raise ValueError("Missing or unsupported initialization was filled")
    records = saved["variable"]["intervals"]
    cursor = times[0]
    for r in records:
        start, end = np.datetime64(r["start"]), np.datetime64(r["end"])
        if (
            start != cursor
            or end > (start.astype("datetime64[M]") + 1).astype("datetime64[s]")
            or r["pc_index"]
            != int(start.astype("datetime64[M]") - np.datetime64("1979-01", "M"))
        ):
            raise ValueError("Noncontiguous or misaligned monthly circulation records")
        cursor = end
    if cursor != times[-1]:
        raise ValueError("Saved interval records do not reach the final snapshot")
    area = data["area"]
    volume = np.where(data["active"], area * data["H"], 0)
    rows = []
    external = correction = 0.0
    position = 0
    initial_content = float(np.nansum(states[0] * volume))
    first_boundary = None
    first_export = None
    first_area = centroid(states[0], area, data["latitude"], data["longitude"])
    first_volume = centroid(states[0], volume, data["latitude"], data["longitude"])
    for index, (state, time) in enumerate(zip(states, times, strict=True)):
        if (
            not np.isfinite(state[data["active"]]).all()
            or state[data["active"]].min() < -2e-11
            or state[data["active"]].max() > 1 + 2e-11
        ):
            raise ValueError("Saved anomaly violates finite/initial envelope")
        while (
            position < len(records) and np.datetime64(records[position]["end"]) <= time
        ):
            r = records[position]
            external += r["external_outward_K_m3"]
            correction += r["divergence_correction_K_m3"]
            if first_export is None and external >= 1e-6 * initial_content:
                first_export = r["end"]
            position += 1
        content = float(np.nansum(state * volume))
        change = content - initial_content
        residual = change + external - correction
        relative = abs(residual) / max(abs(change), abs(external), abs(correction), 1.0)
        if relative > 1e-10:
            raise ValueError("Saved snapshot budget failed")
        footprint = data["core"] & (state >= 0.001)
        if first_boundary is None and np.any(footprint & distances["boundary_cells"]):
            first_boundary = str(time)
        row = {
            "index": index,
            "timestamp": str(time),
            "elapsed_days": float((time - times[0]) / np.timedelta64(1, "D")),
            "minimum_K": float(state[data["active"]].min()),
            "peak_K": float(state[data["active"]].max()),
            "content_K_m3": content,
            "external_outward_K_m3": external,
            "divergence_correction_K_m3": correction,
            "budget_residual_K_m3": residual,
            "relative_budget_residual": relative,
        }
        for threshold in THRESHOLDS:
            row[f"area_above_{threshold}_K_m2"] = float(
                area[data["active"] & (state > threshold)].sum()
            )
        for kind, weights, first in [
            ("area", area, first_area),
            ("volume", volume, first_volume),
        ]:
            result = centroid(state, weights, data["latitude"], data["longitude"])
            row.update({f"{kind}_{key}": value for key, value in result.items()})
            row[f"{kind}_centroid_weak_or_ambiguous"] = (
                result["latitude"] is None
                or result["positive_weight"] < 1e-8 * first["positive_weight"]
                or row["peak_K"] < 1e-6
            )
            row[f"{kind}_displacement_km"] = (
                great_circle(
                    xyz(first["latitude"], first["longitude"]),
                    xyz(result["latitude"], result["longitude"]),
                )
                if result["latitude"] is not None
                else None
            )
        for key, values in distances.items():
            if key != "boundary_cells":
                row[f"footprint_min_{key}"] = minimum(values, footprint)
        rows.append(row)
    loss = initial_content - rows[-1]["content_K_m3"]
    initial_cells_lat = data["latitude"][selected[:, 0]]
    lon = (data["longitude"][selected[:, 1]] + 180) % 360 - 180
    summary = {
        "region": region,
        "hemisphere": REGIONS[region]["hemisphere"],
        "verified_original_integrity_sha256": integrity_before,
        "source_execution": {
            key: saved[key]
            for key in (
                "model_version",
                "acceleration",
                "seconds",
                "peak_rss_bytes",
                "static_identity",
                "pc_ekman_identity",
            )
        },
        "initial_square": saved["initial_square"],
        "nominal_bounds_note": "Selection window on cell centres. Actual selected parent footprints extend +/-0.25 degrees about ordinary coarse centres; initial wet area is authoritative, not rectangle area.",
        "selected_parent_footprint_bounds": dict(
            south=float(initial_cells_lat.min() - 0.25),
            north=float(initial_cells_lat.max() + 0.25),
            west=float(lon.min() - 0.25),
            east=float(lon.max() + 0.25),
        ),
        "initial_distance": {
            key: minimum(value, patch)
            for key, value in distances.items()
            if key != "boundary_cells"
        },
        "coverage": {
            "core_area_m2": float(area[data["core"]].sum()),
            "active_area_m2": float(area[data["active"]].sum()),
            "core_fraction_of_active_area": float(
                area[data["core"]].sum() / area[data["active"]].sum()
            ),
            "unsupported_active_cells": int((data["active"] & ~data["core"]).sum()),
            "physical_land_blocks": int((data["ocean_fraction"] == 0).sum()),
            "mixed_coastal_blocks": int(
                (
                    (data["ocean_fraction"] > 0) & (data["ocean_fraction"] < 1 - 1e-12)
                ).sum()
            ),
        },
        "boundary": boundary,
        "appreciable_contact": {
            "anomaly_threshold_K": 0.001,
            "first_saved_boundary_contact": first_boundary,
            "first_integrated_export_above_1e_6_initial_content": first_export,
            "timing_resolution": "Boundary-contact detection is weekly; first true contact may precede detection. Integrated export is from exact RK quadrature; substep geography was not stored.",
        },
        "content_change_attribution": {
            "boundary_export_K_m3": external,
            "divergence_correction_K_m3": correction,
            "net_content_loss_K_m3": loss,
            "boundary_fraction_of_net_loss": external / loss if loss else None,
            "divergence_fraction_of_net_loss": -correction / loss if loss else None,
            "interpretation": "Signed budget fractions, not numerical-diffusion or physical heat-loss fractions.",
        },
        "maximum_saved_budget_residual": max(
            r["relative_budget_residual"] for r in rows
        ),
        "maximum_interval_budget_residual": max(
            r["relative_budget_residual"] for r in records
        ),
        "maximum_CFL": max(r["max_absolute_face_CFL"] for r in records),
        "centroid_convention": "Positive anomaly weighted spherical-vector centroid, separate area/volume weights; weak if positive weight below 1e-8 of initial, peak below 1e-6 K, or resultant fraction below 1e-6. Longitude is circular; spread/displacement use great-circle km.",
        "initial": rows[0],
        "final": rows[-1],
        "frames": rows,
    }
    output = root / "runs/paint_drop_audit" / region
    output.mkdir(parents=True, exist_ok=True)
    (output / "audit.json").write_text(json.dumps(summary, indent=2, allow_nan=False))
    with (output / "frames.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    snapshots = [
        int(np.argmin(abs(times - np.datetime64(t))))
        for t in ["1979-02-01", "1980-02-01", "1982-02-01", "1984-02-01"]
    ]
    np.savez_compressed(
        output / "figure_fields.npz",
        latitude=data["latitude"],
        longitude=data["longitude"],
        area=area,
        H=data["H"],
        core=data["core"],
        active=data["active"],
        ocean_fraction=data["ocean_fraction"],
        fields=states[snapshots],
        timestamps=times[snapshots],
        east=data["east"],
        south=data["south"],
    )
    if checksum(source / "integrity.json") != integrity_before:
        raise ValueError("Original evidence changed during read-only audit")
    return summary


def figures(root, summaries):
    """Four compact scientific figures from saved, verified diagnostic snapshots."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.ticker import FuncFormatter

    output = root / "runs/paint_drop_audit"
    fig, axes = plt.subplots(
        2, len(summaries), figsize=(18, 8), constrained_layout=True, squeeze=False
    )
    for column, summary in enumerate(summaries):
        region = summary["region"]
        target = REGIONS[region]["target"][1]
        with np.load(output / region / "figure_fields.npz") as f:
            lat = f["latitude"]
            lon = target + (f["longitude"] - target + 180) % 360 - 180
            order = np.argsort(lon)
            lon = lon[order]
            fields = f["fields"][:, :, order]
            core = f["core"][:, order]
            ocean = f["ocean_fraction"][:, order]
            extent = np.any(fields >= 0.001, axis=0)
            rows, cols = np.where(extent)
            ylo, yhi = (
                max(float(lat.min()), float(lat[rows].min()) - 5),
                min(float(lat.max()), float(lat[rows].max()) + 5),
            )
            xlo, xhi = (
                max(float(lon.min()), float(lon[cols].min()) - 5),
                min(float(lon.max()), float(lon[cols].max()) + 5),
            )
            context = np.where(ocean == 0, 0, np.where(core, 2, 1))
            # Supported face-equivalent mean velocities, not interpolated currents.
            north = np.r_[np.full((1, f["south"].shape[1]), np.nan), f["south"][:-1]]
            u = (f["east"] + np.roll(f["east"], 1, 1)) / (
                2 * f["H"] * 6371000 * np.deg2rad(0.5)
            )
            v = -(f["south"] + north) / (
                2
                * f["H"]
                * 6371000
                * np.cos(np.deg2rad(lat))[:, None]
                * np.deg2rad(0.5)
            )
            u, v = u[:, order], v[:, order]
            for row, index in enumerate([0, 3]):
                ax = axes[row, column]
                ax.pcolormesh(
                    lon,
                    lat,
                    context,
                    cmap=ListedColormap(["#666666", "#d2d2d2", "#f8f8f8"]),
                    vmin=0,
                    vmax=2,
                    shading="nearest",
                    rasterized=True,
                )
                image = ax.pcolormesh(
                    lon,
                    lat,
                    np.ma.masked_where(~core | (fields[index] < 1e-6), fields[index]),
                    cmap="viridis",
                    vmin=0,
                    vmax=1,
                    shading="nearest",
                    rasterized=True,
                )
                if row == 0:
                    for i, colour, label in [
                        (1, "#d95f02", "year 1"),
                        (2, "#1b9e77", "year 3"),
                        (3, "#e7298a", "year 5"),
                    ]:
                        if np.nanmax(fields[i]) > 0.01:
                            ax.contour(
                                lon,
                                lat,
                                fields[i],
                                levels=[0.01],
                                colors=[colour],
                                linewidths=0.8,
                            )
                    stride = 8
                    xx, yy = np.meshgrid(lon[::stride], lat[::stride])
                    valid = core[::stride, ::stride]
                    arrows = ax.quiver(
                        xx[valid],
                        yy[valid],
                        u[::stride, ::stride][valid],
                        v[::stride, ::stride][valid],
                        color="#303030",
                        scale=1.0,
                        scale_units="inches",
                        width=0.002,
                    )
                    ax.quiverkey(
                        arrows,
                        0.82,
                        0.04,
                        0.1,
                        "0.1 m/s",
                        labelpos="E",
                        coordinates="axes",
                        fontproperties={"size": 6},
                    )
                b = summary["selected_parent_footprint_bounds"]
                west = target + (b["west"] - target + 180) % 360 - 180
                east = west + (b["east"] - b["west"])
                ax.plot(
                    [west, east, east, west, west],
                    [b["south"], b["south"], b["north"], b["north"], b["south"]],
                    color="red",
                    lw=0.9,
                )
                ax.set(
                    xlim=(xlo, xhi),
                    ylim=(ylo, yhi),
                    title=f"{REGIONS[region]['title']} · {'initial' if row == 0 else 'year 5'}",
                    xlabel="Longitude (°E)",
                    ylabel="Latitude (°N)",
                )
                ax.xaxis.set_major_formatter(
                    FuncFormatter(lambda value, pos: f"{(value + 180) % 360 - 180:.0f}")
                )
                ax.grid(alpha=0.2)
    fig.colorbar(
        image,
        ax=axes.ravel().tolist(),
        label="Synthetic anomaly (K), fixed 0–1",
        shrink=0.7,
    )
    fig.suptitle(
        "Grey: source-classified land; light grey: unsupported/inactive ocean; white: core below 10⁻⁶ K. Red: initial parent footprints.\nOrange/green/magenta contours: years 1/3/5. Arrows: supported mean face-equivalent velocity; not gap-filled.",
        fontsize=10,
    )
    fig.savefig(output / "regions_initial_final.png", dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(9, 4), constrained_layout=True)
    for s in summaries:
        ax.plot(
            [r["elapsed_days"] for r in s["frames"]],
            [r["peak_K"] for r in s["frames"]],
            label=REGIONS[s["region"]]["title"],
        )
    ax.set(xlabel="Elapsed days", ylabel="Peak anomaly (K)", ylim=(0, 1.02))
    ax.legend()
    ax.grid(alpha=0.3)
    fig.savefig(output / "peak_anomaly.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True)
    for s in summaries:
        t = [r["elapsed_days"] for r in s["frames"]]
        label = REGIONS[s["region"]]["title"]
        axes[0].plot(t, [r["area_displacement_km"] for r in s["frames"]], label=label)
        axes[1].plot(t, [r["area_spread_km"] for r in s["frames"]], label=label)
    axes[0].set(ylabel="Area-weighted centroid displacement (km)")
    axes[1].set(ylabel="Area-weighted RMS spread (km)")
    for ax in axes:
        ax.set_xlabel("Elapsed days")
        ax.grid(alpha=0.3)
        ax.legend()
    fig.suptitle(
        "Spherical positive-anomaly centroids; not parcel trajectories. Separate volume-weighted results are in CSV."
    )
    fig.savefig(output / "centroid_spread.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), constrained_layout=True)
    for ax, s in zip(axes.ravel(), summaries, strict=True):
        t = np.array([r["elapsed_days"] for r in s["frames"]])
        initial = s["initial"]["content_K_m3"]
        content = np.array([r["content_K_m3"] for r in s["frames"]]) / initial
        external = np.array([r["external_outward_K_m3"] for r in s["frames"]]) / initial
        correction = (
            np.array([r["divergence_correction_K_m3"] for r in s["frames"]]) / initial
        )
        ax.plot(t, content, label="remaining content / initial")
        ax.plot(t, -external, label="− outward boundary export / initial")
        ax.plot(t, correction, label="divergence correction / initial")
        ax.plot(t, 1 - external + correction, "k--", lw=0.8, label="budget prediction")
        ax.set(
            title=REGIONS[s["region"]]["title"],
            xlabel="Elapsed days",
            ylabel="Fraction of initial K m³",
        )
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle(
        "Temperature-gradient advection is not conservative dye transport; divergence is an explicit content contribution."
    )
    fig.savefig(output / "content_budget.png", dpi=160)
    plt.close(fig)
