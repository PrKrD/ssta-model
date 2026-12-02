"""Array-only offline circulation comparison, preserving unknown face transports."""

import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.paint_drop_audit import xyz
from ssta_model.analysis.transport_coverage import boundary_summary, mask_rows, patches
from ssta_model.data.preview import preview_inputs
from ssta_model.physics.masked_advection import supported_geometry
from ssta_model.physics.paired_exchange import paired_exchange

RHO_CP = 1025.0 * 3990.0
YEAR = 31557600.0

# These named geographical diagnostic boxes supplement, never replace, the
# established area-weighted ocean regions. Bounds are analysis selections only.
BOXES = {
    "Gulf Stream": (30, 45, -80, -40),
    "Labrador Greenland": (50, 80, -65, -10),
    "Kuroshio": (25, 45, 125, 170),
    "Brazil Malvinas": (-55, -30, -65, -35),
    "ACC": (-65, -45, -180, 180),
    "Nordic Seas": (60, 80, -20, 40),
    "Arctic edge": (75, 90, -180, 180),
    "Antarctic edge": (-90, -65, -180, 180),
    "Mediterranean": (30, 46, -6, 37),
    "Black Sea": (40, 48, 27, 42),
}


def domains(lat, lon):
    yy, xx = np.meshgrid(lat, (lon + 180) % 360 - 180, indexing="ij")
    result = {
        name: region_cells(yy.ravel(), xx.ravel(), name).reshape(yy.shape)
        for name in REGION_NAMES
    }
    for name, (s, n, w, e) in BOXES.items():
        result[name] = (yy >= s) & (yy <= n) & (xx >= w) & (xx < e)
    return result


def quantiles(value, weight, probabilities=(0.01, 0.5, 0.99)):
    good = np.isfinite(value) & np.isfinite(weight) & (weight > 0)
    v, w = np.asarray(value)[good], np.asarray(weight)[good]
    if not len(v):
        return [None for _ in probabilities]
    order = np.argsort(v)
    return np.interp(probabilities, np.cumsum(w[order]) / w.sum(), v[order]).tolist()


def weighted_stats(field, area, use):
    use = use & np.isfinite(field) & (area > 0)
    if not use.any():
        return {"cells": 0}
    v, w = field[use], area[use]
    return {
        "cells": int(use.sum()),
        "area_m2": float(w.sum()),
        "mean": float(np.average(v, weights=w)),
        "rms": float(np.sqrt(np.average(v * v, weights=w))),
        "min": float(v.min()),
        "max": float(v.max()),
        "p01_p50_p99": quantiles(v, w),
    }


def vector_comparison(u, v, reference_u, reference_v, area, use, *, units="m_s"):
    """Area-weighted common finite support; centred vector correlation explicit."""
    use = use & np.isfinite(u + v + reference_u + reference_v) & (area > 0)
    if not use.any():
        return {"cells": 0}
    a = np.stack([u[use], v[use]], axis=-1)
    b = np.stack([reference_u[use], reference_v[use]], axis=-1)
    w = area[use]
    mean_a, mean_b = np.average(a, axis=0, weights=w), np.average(b, axis=0, weights=w)
    ac, bc = a - mean_a, b - mean_b
    scale = np.sqrt(np.sum(w[:, None] * ac**2) * np.sum(w[:, None] * bc**2))
    speed_a, speed_b = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
    nonzero = (speed_a > 0) & (speed_b > 0)
    angle = np.rad2deg(
        np.arccos(
            np.clip(
                np.sum(a[nonzero] * b[nonzero], axis=1)
                / (speed_a[nonzero] * speed_b[nonzero]),
                -1,
                1,
            )
        )
    )
    result = {
        "cells": int(use.sum()),
        "common_area_m2": float(w.sum()),
        "vector_rms_difference_m_s": float(
            np.sqrt(np.average(np.sum((a - b) ** 2, axis=1), weights=w))
        ),
        "u_rms_difference_m_s": float(
            np.sqrt(np.average((a[:, 0] - b[:, 0]) ** 2, weights=w))
        ),
        "v_rms_difference_m_s": float(
            np.sqrt(np.average((a[:, 1] - b[:, 1]) ** 2, weights=w))
        ),
        "centred_vector_correlation": float(np.sum(w[:, None] * ac * bc) / scale)
        if scale
        else None,
        "mean_direction_difference_degrees": float(
            np.average(angle, weights=w[nonzero])
        )
        if nonzero.any()
        else None,
        "direction_over_90_degrees_area_fraction": float(
            w[nonzero][angle > 90].sum() / w[nonzero].sum()
        )
        if nonzero.any()
        else None,
        "candidate_speed_rms_m_s": float(np.sqrt(np.average(speed_a**2, weights=w))),
        "reference_speed_rms_m_s": float(np.sqrt(np.average(speed_b**2, weights=w))),
        "candidate_maximum_speed_m_s": float(speed_a.max()),
        "reference_maximum_speed_m_s": float(speed_b.max()),
    }
    return {k.replace("_m_s", "_" + units): value for k, value in result.items()}


def complete_children(source, coarse, mask):
    valid = source["active"]
    area = np.bincount(
        coarse["mapping"][valid],
        weights=source["area"][valid] * mask[valid],
        minlength=coarse["active"].size,
    ).reshape(coarse["active"].shape)
    return coarse["active"] & (area >= coarse["area"] * (1 - 1e-14))


def geometry(c, u, v, ids):
    """Reuse native face and existing coarse aggregation kernels without integration."""
    source = {k: c[k].values[ids] for k in ["H", "ocean"]}
    source.update(
        latitude=c.latitude.values[ids],
        longitude=c.longitude.values,
        area=c.model_cell_area.values[ids],
        active=c.model_active.values[ids] == 1,
    )
    source["ocean"] = source["ocean"] == 1
    source.update(
        supported_geometry(
            source["latitude"],
            source["area"],
            source["H"],
            u[ids] + c.u_Ek.values[ids],
            v[ids] + c.v_Ek.values[ids],
            source["ocean"],
            source["active"],
        )
    )
    # preview_inputs requires passive scalar members as well as transport. These
    # placeholders are not model states and are not integrated or saved.
    stub = {
        **source,
        "initial": np.zeros_like(source["area"]),
        "following": np.zeros_like(source["area"]),
        "beta": np.zeros((1, *source["active"].shape)),
        "pc": np.zeros(1),
    }
    coarse = preview_inputs(stub, 2)
    for key in ["initial", "following", "beta", "pc", "forcing"]:
        del coarse[key]
    north = np.r_[np.full_like(coarse["south"][:1], np.nan), coarse["south"][:-1]]
    outer = (
        coarse["active"]
        & np.isfinite(coarse["east"])
        & np.isfinite(np.roll(coarse["east"], 1, 1))
        & np.isfinite(coarse["south"])
        & np.isfinite(north)
    )
    coarse["known_outer_faces"] = outer
    for name in ["vector", "faces", "core"]:
        coarse["all_child_" + name] = complete_children(source, coarse, source[name])
    coarse["donor_candidate"] = coarse["all_child_faces"] & outer
    coarse["native_mapping"] = coarse["mapping"]
    return source, coarse


def boundary_distance(lat, lon, core, face_lat, face_lon):
    """Great-circle centre-to-face-midpoint distance, periodic on a sphere."""
    result = np.full(core.shape, np.nan)
    if len(face_lat) and core.any():
        yy, xx = np.meshgrid(lat, lon, indexing="ij")
        chord = cKDTree(xyz(face_lat, face_lon)).query(xyz(yy[core], xx[core]))[0]
        result[core] = 2 * 6371.0 * np.arcsin(np.clip(chord / 2, 0, 1))
    return result


def exchange_summary(data, exchange, use):
    d, a, h = exchange["divergence_m3_s"], data["area"], data["H"]
    use = use & np.isfinite(d)
    if not use.any():
        return {"cells": 0}
    up, down, lam = exchange["up_m3_s"], exchange["down_m3_s"], exchange["lambda"]
    result = {
        "cells": int(use.sum()),
        "area_m2": float(a[use].sum()),
        "up_Sv": float(up[use].sum() / 1e6),
        "down_Sv": float(down[use].sum() / 1e6),
        "net_outward_Sv": float(d[use].sum() / 1e6),
        "upward_area_fraction": float(a[use & (d > 0)].sum() / a[use].sum()),
        "downward_area_fraction": float(a[use & (d < 0)].sum() / a[use].sum()),
        "zero_exchange_area_fraction": float(a[use & (d == 0)].sum() / a[use].sum()),
        "S_u_m_year": weighted_stats(exchange["S_u"] * YEAR, a, use),
        "lambda_s_1": weighted_stats(lam, a, use),
        "gamma_W_m2_K": weighted_stats(RHO_CP * h * lam, a, use),
    }
    tau = np.full(a.shape, np.nan)
    np.divide(1 / 86400, lam, out=tau, where=lam > 0)
    result["positive_obduction_timescale_days"] = weighted_stats(tau, a, use)
    for days in [1, 7, 30, 365.25]:
        result[f"area_fraction_tau_below_{days}_days"] = float(
            a[use & (tau < days)].sum() / a[use].sum()
        )
    return result


def configuration_diagnostics(data, native):
    counts, opens, fields, grid = boundary_summary(data, native)
    exchange = paired_exchange(grid, data["area"], data["H"])
    distance = boundary_distance(
        data["latitude"],
        data["longitude"],
        data["core"],
        fields["open_face_latitude"],
        fields["open_face_longitude"],
    )
    rows = []
    for name, region in domains(data["latitude"], data["longitude"]).items():
        use = region & data["core"]
        row = {"region": name, **exchange_summary(data, exchange, use)}
        if use.any():
            for km in [50, 100, 250, 500]:
                row[f"area_fraction_within_{km}_km_open_face"] = float(
                    data["area"][use & (distance <= km)].sum() / data["area"][use].sum()
                )
            row["boundary_adjacent_up_Sv"] = float(
                exchange["up_m3_s"][use & exchange["boundary_adjacent"]].sum() / 1e6
            )
            row["boundary_adjacent_down_Sv"] = float(
                exchange["down_m3_s"][use & exchange["boundary_adjacent"]].sum() / 1e6
            )
        rows.append(row)
    return counts, opens, fields, exchange, distance, rows


def save_fields(path, data, extras=None, attrs=None, *, verify_existing=False):
    """Float64 numerical fields and explicit byte masks; refuse overwrites."""
    if path.exists() and not verify_existing:
        raise FileExistsError(path)
    shape = data["active"].shape
    values = {}
    for key, value in {**data, **(extras or {})}.items():
        if isinstance(value, np.ndarray) and value.shape == shape:
            if value.dtype == bool:
                value = value.astype("i1")
            values[key] = (("latitude", "longitude"), value)
    ds = xr.Dataset(
        values,
        coords={"latitude": data["latitude"], "longitude": data["longitude"]},
        attrs=attrs or {},
    )
    units = {
        "area": "m2",
        "H": "m",
        "east": "m3 s-1",
        "south": "m3 s-1",
        "divergence_m3_s": "m3 s-1",
        "up_m3_s": "m3 s-1",
        "down_m3_s": "m3 s-1",
        "S_u": "m s-1",
        "lambda": "s-1",
        "distance_to_open_face_km": "km",
        "u_geo": "m s-1",
        "v_geo": "m s-1",
        "M_geo_x": "m2 s-1",
        "M_geo_y": "m2 s-1",
        "M_total_x": "m2 s-1",
        "M_total_y": "m2 s-1",
    }
    for k in ds.data_vars:
        ds[k].attrs["units"] = units.get(k, "1")
    ds.attrs.update(
        face_orientation="east positive eastward; south positive southward; D outward-positive; S_u downward-positive",
        status="Independent offline candidate; no production support or boundary changes",
        geometry="Original computational geometry, not viewer geometry; model area uses R=6371229m, faces R=6371000m",
    )
    if path.exists():
        with xr.open_dataset(path) as saved:
            xr.testing.assert_equal(saved, ds)
        return
    ds.to_netcdf(
        path, encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars}
    )


def coverage_rows(name, source, coarse):
    stages = [
        (k, source[k]) for k in ["active", "geo_available", "vector", "faces", "core"]
    ]
    rows = mask_rows(
        name + " native",
        source["latitude"],
        source["longitude"],
        source["area"],
        source["H"],
        source["active"],
        stages,
    )
    rows.extend(
        mask_rows(
            name + " coarse",
            coarse["latitude"],
            coarse["longitude"],
            coarse["area"],
            coarse["H"],
            coarse["active"],
            [
                (k, coarse[k])
                for k in [
                    "active",
                    "all_child_core",
                    "known_outer_faces",
                    "core",
                    "donor_candidate",
                ]
            ],
        )
    )
    # The final eligibility branches are not sequential waterfall stages.
    for row in rows:
        if row["stage"] in ["known_outer_faces", "core", "donor_candidate"]:
            row["incremental_exclusion_area_m2"] = None
    return rows


def missing_patches(data):
    codes = np.zeros(data["active"].shape, "i1")
    codes[data["active"] & ~data["all_child_vector"]] = 9
    codes[data["active"] & data["all_child_vector"] & ~data["core"]] = 15
    return patches(
        data["active"] & ~data["core"],
        codes,
        data["latitude"],
        data["longitude"],
        data["area"],
        data["ocean_fraction"] > 0,
        "coarse",
    )[1]


def diagnostic_completion(root, candidate, out):
    """Saved-product diagnostics and explicit metadata corrections; no integration."""
    import json

    from ssta_model.analysis.transport_tendencies import write_csv
    from ssta_model.boundary_consistency import write_json
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    folder = out / "diagnostic_completion"
    folder.mkdir(exist_ok=False)
    gradient_rows, extreme_rows, boundary_rows, regional_coverage, native_patches = (
        [],
        [],
        [],
        [],
        [],
    )
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as c:
        c = c.load()
    for h in ["north", "south"]:
        ids = (
            np.flatnonzero(c.latitude.values >= 20)
            if h == "north"
            else np.flatnonzero(c.latitude.values <= -20)
        )
        source = {}
        for route in ["reference", "supplied", "reconstructed"]:
            source[route] = xr.load_dataset(candidate / f"{route}_{h}_native.nc")
        a = source["reference"]
        # Literal source-mask holes, isolated from support erosion and broad
        # latitude/fringe networks in the initial coarse patch CSV.
        for route in ["reference", "supplied"]:
            ds = source[route]
            codes = np.zeros(ds.active.shape, "i1")
            codes[(ds.active.values == 1) & (ds.geo_available.values == 0)] = 9
            _, rows = patches(
                codes == 9,
                codes,
                ds.latitude.values,
                ds.longitude.values,
                ds.area.values,
                ds.ocean.values == 1,
                "native source-vector " + route + " " + h,
            )
            native_patches.extend(rows[:30])
        for route in ["supplied", "reconstructed"]:
            b = source[route]
            for key in ["u_geo", "v_geo", "M_total_x", "M_total_y"]:
                oldg = spherical_gradient(
                    a[key].values,
                    a.latitude.values,
                    a.longitude.values,
                    a.ocean.values == 1,
                )
                newg = spherical_gradient(
                    b[key].values,
                    b.latitude.values,
                    b.longitude.values,
                    b.ocean.values == 1,
                )
                oldnorm, newnorm = np.hypot(*oldg), np.hypot(*newg)
                diffnorm = np.hypot(newg[0] - oldg[0], newg[1] - oldg[1])
                use = (a.active.values == 1) & np.isfinite(oldnorm + newnorm)
                for name, region in domains(
                    a.latitude.values, a.longitude.values
                ).items():
                    gradient_rows.append(
                        {
                            "route": route,
                            "hemisphere": h,
                            "field": key,
                            "region": name,
                            "derivative_units": "s-1"
                            if key.startswith("u_") or key.startswith("v_")
                            else "m s-1",
                            "reference": weighted_stats(
                                oldnorm, a.area.values, use & region
                            ),
                            "candidate": weighted_stats(
                                newnorm, a.area.values, use & region
                            ),
                            "gradient_difference": weighted_stats(
                                diffnorm, a.area.values, use & region
                            ),
                        }
                    )
        # Inspect exact face-divergence components at native extremes. Same
        # wet-face construction, no derivative smoothing or invented velocities.
        ek = supported_geometry(
            a.latitude.values,
            a.area.values,
            a.H.values,
            c.u_Ek.values[ids],
            c.v_Ek.values[ids],
            a.ocean.values == 1,
            a.active.values == 1,
        )

        def divergence(east, south):
            north = np.r_[np.full_like(south[:1], np.nan), south[:-1]]
            return east - np.roll(east, 1, 1) + south - north

        ekd = divergence(ek["east"], ek["south"])
        for route, ds in source.items():
            velocity_faces = supported_geometry(
                ds.latitude.values,
                ds.area.values,
                np.ones(ds.H.shape),
                ds.u_geo.values,
                ds.v_geo.values,
                ds.ocean.values == 1,
                ds.active.values == 1,
            )
            velocityd = divergence(velocity_faces["east"], velocity_faces["south"])
            hx, hy = spherical_gradient(
                ds.H.values,
                ds.latitude.values,
                ds.longitude.values,
                ds.ocean.values == 1,
            )
            hslope = np.hypot(hx, hy)
            yy, xx = np.meshgrid(ds.latitude.values, ds.longitude.values, indexing="ij")
            # Distances to exact coast zero faces and unavailable vector centres
            # are geographical context, not ocean-path distances.
            land = ds.ocean.values == 0
            unknown = (ds.ocean.values == 1) & (ds.vector.values == 0)
            trees = {
                name: cKDTree(xyz(yy[mask], xx[mask]))
                for name, mask in [
                    ("land_centre", land),
                    ("unknown_vector_centre", unknown),
                ]
                if mask.any()
            }
            for key in ["lambda", "S_u"]:
                val = ds[key].values
                valid = np.flatnonzero(np.isfinite(val))
                selected = valid[np.argsort(abs(val.ravel()[valid]))[-10:][::-1]]
                for i in selected:
                    y, x = np.unravel_index(i, val.shape)
                    d = float(ds.divergence_m3_s.values[y, x])
                    row = {
                        "route": route,
                        "hemisphere": h,
                        "field": key,
                        "latitude": float(yy[y, x]),
                        "longitude": float((xx[y, x] + 180) % 360 - 180),
                        "value": float(val[y, x]),
                        "H_m": float(ds.H.values[y, x]),
                        "H_slope_m_m": float(hslope[y, x])
                        if np.isfinite(hslope[y, x])
                        else None,
                        "u_geo_m_s": float(ds.u_geo.values[y, x]),
                        "v_geo_m_s": float(ds.v_geo.values[y, x]),
                        "D_total_m3_s": d,
                        "D_Ekman_m3_s": float(ekd[y, x]),
                        "D_geo_m3_s": d - float(ekd[y, x]),
                        "H_times_geostrophic_velocity_divergence_m3_s": float(
                            ds.H.values[y, x] * velocityd[y, x]
                        ),
                        "H_variation_discrete_remainder_m3_s": d
                        - float(ekd[y, x])
                        - float(ds.H.values[y, x] * velocityd[y, x]),
                    }
                    for name, tree in trees.items():
                        chord = tree.query(
                            xyz(np.array([yy[y, x]]), np.array([xx[y, x]]))
                        )[0][0]
                        row["distance_to_" + name + "_km"] = float(
                            2 * 6371 * np.arcsin(np.clip(chord / 2, 0, 1))
                        )
                    extreme_rows.append(row)
        # Compare both route exchange fields on identical native-face support.
        for route in ["supplied", "reconstructed"]:
            b = source[route]
            common = np.isfinite(a.divergence_m3_s.values + b.divergence_m3_s.values)
            newonly = np.isfinite(b.divergence_m3_s.values) & ~np.isfinite(
                a.divergence_m3_s.values
            )
            for name, use in [("common", common), ("new_only", newonly)]:
                row = {"route": route, "hemisphere": h, "population": name}
                for label, ds in [("reference", a), ("candidate", b)]:
                    row[label] = exchange_summary(
                        {"area": ds.area.values, "H": ds.H.values},
                        {
                            k: ds[k].values
                            for k in [
                                "divergence_m3_s",
                                "up_m3_s",
                                "down_m3_s",
                                "S_u",
                                "lambda",
                            ]
                        },
                        use,
                    )
                write_json(folder / f"{route}_{h}_{name}_native_exchange.json", row)
        for name in ["Reference", "E1", "E2", "E3"]:
            with (
                xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds,
                xr.open_dataset(candidate / f"{name}_{h}_open_faces.nc") as ff,
            ):
                outside = ff.open_outside.values
                for region, mask in domains(
                    ds.latitude.values, ds.longitude.values
                ).items():
                    use = mask & (ds.active.values == 1)
                    core = use & (ds.core.values == 1)
                    denom = float(ds.area.values[use].sum())
                    regional_coverage.append(
                        {
                            "configuration": name,
                            "hemisphere": h,
                            "region": region,
                            "active_area_m2": denom,
                            "eligible_area_m2": float(ds.area.values[core].sum()),
                            "percent_active_area": float(
                                100 * ds.area.values[core].sum() / denom
                            )
                            if denom
                            else None,
                            "eligible_volume_m3": float(
                                (ds.area.values * ds.H.values)[core].sum()
                            ),
                        }
                    )
                olat, olon = (
                    ff.open_face_latitude.values,
                    (ff.open_face_longitude.values + 180) % 360 - 180,
                )
                conditions = {
                    "all": np.ones(len(outside), bool),
                    "near_imposed_20_degree_edge": abs(olat) < 21,
                    "outside_lacks_complete_vector_children": ds.all_child_vector.values.ravel()[
                        outside
                    ]
                    != 1,
                    "outside_lacks_complete_native_faces": ds.all_child_faces.values.ravel()[
                        outside
                    ]
                    != 1,
                    "outside_has_known_coarse_outer_faces": ds.known_outer_faces.values.ravel()[
                        outside
                    ]
                    == 1,
                    "north_of_80_or_south_of_80": abs(olat) > 80,
                }
                for region, (s, n, w, e) in BOXES.items():
                    conditions[region] = (
                        (olat >= s) & (olat <= n) & (olon >= w) & (olon < e)
                    )
                for category, use in conditions.items():
                    f = ff.open_outward_m3_s.values[use]
                    boundary_rows.append(
                        {
                            "configuration": name,
                            "hemisphere": h,
                            "category": category,
                            "nonzero_faces": int(use.sum()),
                            "wet_length_km": float(
                                ff.open_known_native_wet_length_m.values[use].sum()
                                / 1000
                            ),
                            "inflow_Sv": float(-np.minimum(f, 0).sum() / 1e6),
                            "outflow_Sv": float(np.maximum(f, 0).sum() / 1e6),
                        }
                    )
        for ds in source.values():
            ds.close()
    write_json(folder / "gradient_comparisons.json", gradient_rows)
    write_csv(folder / "native_exchange_extremes.csv", extreme_rows)
    write_csv(folder / "boundary_geography.csv", boundary_rows)
    write_csv(folder / "regional_coverage.csv", regional_coverage)
    write_csv(folder / "native_source_missing_patches.csv", native_patches)
    # Initial source-level statistics used cosine weights correctly for means,
    # but their sum was mislabelled m². Retain original records and give the
    # exact physical-area conversion, rather than rewriting execution evidence.
    factor = 6371229.0**2 * np.deg2rad(0.125) * 2 * np.sin(np.deg2rad(0.125 / 2))
    record = json.loads((out / "route_comparison.json").read_text())[
        "source_extratropical"
    ]
    corrected = {**record, "common_area_m2": record["common_area_m2"] * factor}
    write_json(
        folder / "units_corrections.json",
        {
            "source_statistics_correction": "Initial source_inspection finite_fields area_m2 and route_comparison source_extratropical common_area_m2 are sums of cosine(latitude) weights, not m². Means/RMS/correlation/direction unchanged; multiply those source-only sums by the exact spherical area factor below. All target-native/coarse areas were already physical m² and unchanged.",
            "source_cosine_weight_to_m2": factor,
            "corrected_source_route_comparison": corrected,
            "transport_statistic_keys": "In initial current_comparisons records whose quantity is depth_integrated_geostrophic_transport_m2_s, vector metric keys ending m_s carry m²/s as stated by quantity; use the quantity unit, not that inherited generic key suffix. Numerical values unchanged.",
            "source_error_units": "err_u/err_v units m retained; not inferred to be m/s or used as confidence intervals.",
            "patch_labels": "Initial missing_patches coarse cause 9 includes source-vector/Ekman/active-domain child loss, not interpolation alone. Supplementary native source-vector patch CSV isolates missing supplied/reconstructed geostrophic data. Initial cause 15 includes native/coarse stencil and child-completeness support losses. No production masks changed.",
        },
    )
    return folder


def gross_net(candidate, out):
    """Native gross versus coarse net exchange on exactly the same footprints."""
    from ssta_model.analysis.transport_tendencies import write_csv
    from ssta_model.data.preview import block_layout

    path = out / "diagnostic_completion/coarse_gross_net_exchange.csv"
    if path.exists():
        raise FileExistsError(path)
    rows = []
    for name, route in [
        ("Reference", "reference"),
        ("E1", "supplied"),
        ("E2", "reference"),
        ("E3", "supplied"),
    ]:
        for h in ["north", "south"]:
            with (
                xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as coarse,
                xr.open_dataset(candidate / f"{route}_{h}_native.nc") as native,
            ):
                mapping, _, _, _ = block_layout(
                    native.latitude.values, native.longitude.values, 2
                )
                use = (native.active.values == 1) & (
                    coarse.core.values.ravel()[mapping] == 1
                )
                assert np.isfinite(native.divergence_m3_s.values[use]).all()
                native_d = native.divergence_m3_s.values[use]
                total = np.bincount(
                    mapping[use], weights=native_d, minlength=coarse.core.size
                ).reshape(coarse.core.shape)
                core = coarse.core.values == 1
                # Independent internal-face cancellation when summing native
                # children must reproduce actual aggregated coarse divergence.
                np.testing.assert_allclose(
                    total[core],
                    coarse.divergence_m3_s.values[core],
                    rtol=1e-10,
                    atol=1e-7,
                )
                rows.append(
                    {
                        "configuration": name,
                        "hemisphere": h,
                        "native_gross_up_Sv": float(
                            native.up_m3_s.values[use].sum() / 1e6
                        ),
                        "native_gross_down_Sv": float(
                            native.down_m3_s.values[use].sum() / 1e6
                        ),
                        "coarse_net_up_Sv": float(
                            coarse.up_m3_s.values[core].sum() / 1e6
                        ),
                        "coarse_net_down_Sv": float(
                            coarse.down_m3_s.values[core].sum() / 1e6
                        ),
                        "maximum_child_sum_coarse_D_difference_m3_s": float(
                            abs(total[core] - coarse.divergence_m3_s.values[core]).max()
                        ),
                    }
                )
    write_csv(path, rows)
    return path
