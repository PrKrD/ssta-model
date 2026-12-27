"""V01 read-only source-to-core attribution, known-face recovery and boundaries."""

import json
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import label
from scipy.spatial import cKDTree

from ssta_model.analysis.circulation import periodic_geostrophy
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.paint_drop_audit import xyz
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.historical_transport import load_context
from ssta_model.physics.masked_advection import (
    MaskedMUSCL,
    WetFaces,
    neighbours,
    supported_geometry,
)
from ssta_model.physics.paired_exchange import temperature_forms
from ssta_model.transport_verification import settings

CAUSES = {
    0: "applied core",
    1: "physical land",
    2: "excluded tropics",
    3: "missing/invalid H",
    4: "missing atmospheric coefficients",
    5: "missing historical initialization",
    6: "retained original temperature-domain restriction",
    7: "MDT source domain or nearest raw gap",
    8: "source geostrophic derivative support",
    9: "strict geostrophic interpolation support",
    10: "missing Ekman velocity/transport",
    11: "native incomplete shared faces",
    12: "native extra MUSCL/exterior ring",
    13: "coarse native-child completeness",
    14: "coarse incomplete outer faces",
    15: "coarse extra MUSCL/exterior ring",
}


def periodic_labels(mask):
    """Four-neighbour ocean components, periodic longitude only."""
    labels, n = label(mask)
    parent = np.arange(n + 1)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in zip(labels[:, 0], labels[:, -1]):
        if a and b:
            parent[find(a)] = find(b)
    ids = np.array([find(i) for i in range(n + 1)])
    unique = np.unique(ids[1:])
    mapping = np.zeros(n + 1, int)
    for i, k in enumerate(unique, 1):
        mapping[ids == k] = i
    return mapping[labels]


def mask_rows(geometry, lat, lon, area, depth, active, stages):
    yy, xx = np.meshgrid(lat, lon, indexing="ij")
    rows = []
    for region in REGION_NAMES:
        domain = region_cells(yy.ravel(), xx.ravel(), region).reshape(area.shape)
        if not (domain & active).any():
            continue
        denominator = float(area[domain & active].sum())
        prior = None
        for stage, mask in stages:
            use = domain & mask
            defined = use & np.isfinite(depth) & (depth > 0)
            total = float(area[use].sum())
            rows.append(
                {
                    "geometry": geometry,
                    "region": region,
                    "stage": stage,
                    "cells": int(use.sum()),
                    "area_m2": total,
                    "percent_active_area": 100 * total / denominator,
                    "volume_where_H_defined_m3": float(
                        np.sum(area[defined] * depth[defined])
                    ),
                    "incremental_exclusion_area_m2": 0.0
                    if prior is None
                    else prior - total,
                }
            )
            prior = total
    return rows


def patches(mask, cause, lat, lon, area, ocean, geometry):
    labels = periodic_labels(mask)
    rows = []
    for k in range(1, int(labels.max()) + 1):
        use = labels == k
        total = float(area[use].sum())
        ys, xs = np.where(use)
        counts = {code: float(area[use & (cause == code)].sum()) for code in CAUSES}
        dominant = max(counts, key=counts.get)
        longitudes = np.sort(np.unique(lon[xs] % 360))
        gaps = np.diff(np.r_[longitudes, longitudes[0] + 360])
        j = int(gaps.argmax())
        west = longitudes[(j + 1) % len(longitudes)]
        width = 360 - float(gaps[j])
        adjacent_land = any(np.any(use & v) for v in neighbours(~ocean, False))
        rows.append(
            {
                "geometry": geometry,
                "patch_id": k,
                "cells": int(use.sum()),
                "area_m2": total,
                "south": float(lat[ys].min()),
                "north": float(lat[ys].max()),
                "west": float((west + 180) % 360 - 180),
                "east": float((west + width + 180) % 360 - 180),
                "longitude_arc_degrees": width,
                "dominant_cause": CAUSES[dominant],
                "dominant_cause_area_fraction": counts[dominant] / total,
                "touches_classified_land": bool(adjacent_land),
                "touches_latitude_cutoff": bool(
                    np.any(use[np.argmin(abs(abs(lat) - 20))])
                ),
                "touches_array_outer_latitude_edge": bool(
                    use[0].any() or use[-1].any()
                ),
                "source_vs_support": "source/data or source-derivative/interpolation gap"
                if dominant in [3, 4, 5, 6, 7, 8, 9, 10]
                else "known-data support/stencil requirement",
                "cause_areas_m2": json.dumps(
                    {CAUSES[c]: v for c, v in counts.items() if v > 0}
                ),
            }
        )
    rows.sort(key=lambda r: r["area_m2"], reverse=True)
    return labels, rows


def wet_face_lengths(native, coarse):
    """Resolved native wet apertures of each aggregated coarse outer face."""
    mapping = coarse["native_mapping"]
    nx = coarse["active"].shape[1]
    east = np.zeros(coarse["active"].shape)
    south = east.copy()
    ocean = native["ocean"]
    ewet = ocean & np.roll(ocean, -1, 1) & np.isfinite(native["east"])
    swet = np.zeros_like(ocean)
    swet[:-1] = ocean[:-1] & ocean[1:] & np.isfinite(native["south"][:-1])
    edge_columns = np.arange(1, ocean.shape[1], 2)
    columns = np.arange(ocean.shape[1]).reshape(-1, 2)
    for y in range(len(east)):
        rows = np.flatnonzero(mapping[:, 0] // nx == y)
        east[y] = (
            np.sum(ewet[np.ix_(rows, edge_columns)], axis=0)
            * 6371000
            * np.deg2rad(0.25)
        )
        last = rows[-1]
        phi = (
            native["latitude"][last] + native["latitude"][min(last + 1, len(ocean) - 1)]
        ) / 2
        south[y] = (
            swet[last, columns].sum(axis=1)
            * 6371000
            * np.cos(np.deg2rad(phi))
            * np.deg2rad(0.25)
        )
    return east, south


def boundary_summary(data, native=None):
    """Actual geometric category masks plus nonzero supported open flux graph."""
    active = data["active"]
    ocean = data.get("ocean", data.get("ocean_fraction", 0) > 0)
    core = data["core"]
    shape = active.shape
    counts = []
    fields = {}
    lat = data["latitude"]
    r = 6371000.0
    resolved = wet_face_lengths(native, data) if native is not None else None
    # Mutually exclusive categories on faces touching active temperature cells.
    for axis, flux, aa, bb, oo, pp, cc, dd in [
        (
            "east",
            data["east"],
            active,
            np.roll(active, -1, 1),
            ocean,
            np.roll(ocean, -1, 1),
            core,
            np.roll(core, -1, 1),
        ),
        (
            "south",
            data["south"][:-1],
            active[:-1],
            active[1:],
            ocean[:-1],
            ocean[1:],
            core[:-1],
            core[1:],
        ),
    ]:
        code = np.zeros(flux.shape, "i1")
        touch = aa | bb
        finite = np.isfinite(flux)
        code[touch] = 6  # unsupported ocean face, unknown or unapplied
        code[touch & (oo != pp)] = 2
        code[touch & finite & (oo & pp) & (cc != dd)] = 5
        code[touch & finite & cc & dd] = 1
        code[touch & ~finite & (oo & pp)] = 4
        fields[axis + "_face_category"] = code
        length = (
            np.full(flux.shape, r * np.deg2rad(0.25 if shape[1] == 1440 else 0.5))
            if axis == "east"
            else np.broadcast_to(
                r
                * np.cos(np.deg2rad((lat[:-1] + lat[1:]) / 2))[:, None]
                * np.deg2rad(0.25 if shape[1] == 1440 else 0.5),
                flux.shape,
            )
        )
        wet_length = (
            length * finite * (oo & pp)
            if resolved is None
            else resolved[0]
            if axis == "east"
            else resolved[1][:-1]
        )
        for k, name in [
            (1, "supported internal"),
            (2, "physical coastline"),
            (4, "missing/active-domain boundary, unknown flux"),
            (5, "supported artificial open"),
            (6, "unsupported/unapplied ocean"),
        ]:
            use = code == k
            known = use & finite
            counts.append(
                {
                    "axis": axis,
                    "category": name,
                    "faces": int(use.sum()),
                    "geometric_length_m": float(length[use].sum()),
                    "known_native_wet_length_m": float(wet_length[use].sum()),
                    "known_faces": int(known.sum()),
                    "known_signed_transport_m3_s": float(flux[known].sum()),
                    "known_absolute_transport_m3_s": float(abs(flux[known]).sum()),
                    "unknown_faces": int((use & ~finite).sum()),
                }
            )
    # Outer latitude edges have no supplied cross-domain transport; do not set to zero.
    for i in [0, -1]:
        counts.append(
            {
                "axis": "outer_latitude",
                "category": "artificial geographic edge",
                "faces": int(active[i].sum()),
                "geometric_length_m": float(
                    active[i].sum()
                    * r
                    * max(0.0, np.cos(np.deg2rad(lat[i])))
                    * np.deg2rad(0.25 if shape[1] == 1440 else 0.5)
                ),
                "known_native_wet_length_m": 0.0,
                "known_faces": 0,
                "known_signed_transport_m3_s": 0.0,
                "known_absolute_transport_m3_s": 0.0,
                "unknown_faces": int(active[i].sum()),
            }
        )
    grid = MaskedMUSCL(
        data["area"] * data["H"],
        core,
        data["east"],
        data["south"],
        connectivity=WetFaces(data["ocean"])
        if native is None
        else WetFaces(native["ocean"], data["native_mapping"]),
    )
    nl = grid.native_left[grid.open]
    nr = grid.native_right[grid.open]
    outside = np.where(grid.has_left[grid.open], nr, nl)
    yl, xl = np.unravel_index(nl, shape)
    yr, xr_ = np.unravel_index(nr, shape)
    face_lat = (lat[yl] + lat[yr]) / 2
    ll = data["longitude"][xl]
    rr = data["longitude"][xr_]
    face_lon = ll + ((rr - ll + 180) % 360 - 180) / 2
    length = np.where(
        grid.axis[grid.open] == 0,
        r * np.deg2rad(0.25 if shape[1] == 1440 else 0.5),
        r
        * np.cos(np.deg2rad(face_lat))
        * np.deg2rad(0.25 if shape[1] == 1440 else 0.5),
    )
    wet_length = length.copy()
    if resolved is not None:
        left_y, left_x = np.unravel_index(nl, shape)
        wet_length = np.where(
            grid.axis[grid.open] == 0,
            resolved[0][left_y, left_x],
            resolved[1][left_y, left_x],
        )
    open_rows = []
    f = grid.outward
    for name, use in [
        ("all", np.ones(len(f), bool)),
        ("inflow", f < 0),
        ("outflow", f > 0),
    ]:
        open_rows.append(
            {
                "category": name,
                "faces": int(use.sum()),
                "geometric_length_m": float(length[use].sum()),
                "known_native_wet_length_m": float(wet_length[use].sum()),
                "signed_outward_transport_m3_s": float(f[use].sum()),
                "absolute_transport_m3_s": float(abs(f[use]).sum()),
                "inflow_m3_s": float(-np.minimum(f[use], 0).sum()),
                "outflow_m3_s": float(np.maximum(f[use], 0).sum()),
            }
        )
    fields.update(
        open_native_left=nl,
        open_native_right=nr,
        open_outside=outside,
        open_face_latitude=face_lat,
        open_face_longitude=face_lon,
        open_outward_m3_s=f,
        open_geometric_length_m=length,
        open_known_native_wet_length_m=wet_length,
    )
    return counts, open_rows, fields, grid


def run(root, out):
    root = Path(root)
    folder = out / "coverage"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as ds:
        c = ds.load()
    lat = c.latitude.values
    lon = c.longitude.values
    area = c.model_cell_area.values
    H = c.H.values
    ocean = c.ocean.values == 1
    active = c.model_active.values == 1
    with xr.open_dataset(settings(root)["gap_feasibility"]["source"]) as ds:
        slat = ds.LAT.values
        slon = ds.LON0_720.values[:-1]
        eta = ds.MDOT.values[0, :, :-1].astype(float) / 100
    ug, vg = periodic_geostrophy(eta, slat, slon)
    iy = np.clip(
        np.rint((lat - slat[0]) / (slat[1] - slat[0])).astype(int), 0, len(slat) - 1
    )
    ix = np.rint(((lon - slon[0]) % 360) / (slon[1] - slon[0])).astype(int) % len(slon)
    inside = (lat >= slat.min()) & (lat <= slat.max())
    raw = inside[:, None] & np.isfinite(eta[np.ix_(iy, ix)])
    derivative = (
        inside[:, None]
        & np.isfinite(ug[np.ix_(iy, ix)])
        & np.isfinite(vg[np.ix_(iy, ix)])
    )
    extra = (abs(lat[:, None]) >= 20) & np.ones(ocean.shape, bool)
    reg = np.zeros_like(ocean)
    initial = reg.copy()
    native_faces = reg.copy()
    native_core = reg.copy()
    native_vector = reg.copy()
    for h in ["north", "south"]:
        with xr.open_dataset(root / f"data/processed/{h}_regression.nc") as ds:
            ids = np.rint((90 - ds.latitude.values) * 4).astype(int)
            reg[ids] = np.isfinite(ds.coefficient.values).all(axis=0)
        with xr.open_dataset(root / f"data/processed/{h}_era5_ssta.nc") as ds:
            initial[ids] = np.isfinite(ds.sst_anomaly.isel(time=0).values)
    hvalid = np.isfinite(H) & (H > 0)
    geo = np.isfinite(c.u_geo.values) & np.isfinite(c.v_geo.values)
    ek = np.isfinite(c.u_Ek.values) & np.isfinite(c.v_Ek.values)
    stages = [
        ("ocean", ocean),
        ("extratropical", ocean & extra),
        ("valid H", ocean & extra & hvalid),
        ("finite regression", ocean & extra & hvalid & reg),
        ("finite initialization", ocean & extra & hvalid & reg & initial),
        ("retained active domain", active),
    ]
    remaining = active.copy()
    cause = np.zeros(ocean.shape, "i1")
    cause[~ocean] = 1
    cause[ocean & ~extra] = 2
    prior = ocean & extra
    for code, mask in [
        (3, hvalid),
        (4, reg),
        (5, initial),
        (6, active),
        (7, raw),
        (8, derivative),
        (9, geo),
        (10, ek),
    ]:
        cause[prior & ~mask] = code
        prior &= mask
        if code >= 7:
            remaining &= mask
            stages.append((CAUSES[code], remaining.copy()))
    native_data = {}
    coarse = []
    patch_rows = []
    face_rows = []
    open_rows = []
    recovery = []
    identity = []
    for h, item in context["hemispheres"].items():
        data = item["data"]
        ids = np.flatnonzero(lat >= 20) if h == "north" else np.flatnonzero(lat <= -20)
        source = {
            "latitude": lat[ids],
            "longitude": lon,
            "area": area[ids],
            "H": H[ids],
            "ocean": ocean[ids],
            "active": active[ids],
        }
        geom = supported_geometry(
            source["latitude"],
            source["area"],
            source["H"],
            c.u_geo.values[ids] + c.u_Ek.values[ids],
            c.v_geo.values[ids] + c.v_Ek.values[ids],
            source["ocean"],
            source["active"],
        )
        source.update(geom)
        native_data[h] = source
        native_faces[ids] = geom["faces"]
        native_core[ids] = geom["core"]
        native_vector[ids] = geom["vector"]
        assert np.array_equal(geom["vector"], active[ids] & geo[ids] & ek[ids])
        localcause = cause[ids].copy()
        localcause[source["active"] & ~geom["faces"] & (localcause == 0)] = 11
        localcause[geom["faces"] & ~geom["core"] & (localcause == 0)] = 12
        cause[ids] = localcause
        mapping = data["native_mapping"]
        shape = data["active"].shape

        def complete(mask):
            good = np.bincount(
                mapping[source["active"]],
                weights=source["area"][source["active"]] * mask[source["active"]],
                minlength=np.prod(shape),
            ).reshape(shape)
            return data["active"] & (good >= data["area"] * (1 - 1e-14))

        child_core = complete(geom["core"])
        child_faces = complete(geom["faces"])
        child_vector = complete(geom["vector"])
        north = np.r_[np.full((1, shape[1]), np.nan), data["south"][:-1]]
        outer = (
            data["active"]
            & np.isfinite(data["east"])
            & np.isfinite(np.roll(data["east"], 1, 1))
            & np.isfinite(north)
            & np.isfinite(data["south"])
        )
        coarse_faces = child_core & outer
        core = coarse_faces.copy()
        for neighbor in neighbours(coarse_faces | (data["ocean_fraction"] == 0)):
            core &= neighbor
        np.testing.assert_array_equal(core, data["core"])
        codes = np.zeros(shape, "i1")
        sizes = np.prod(shape)
        contribution = []
        for code in range(1, 13):
            contribution.append(
                np.bincount(
                    mapping[source["active"]],
                    weights=source["area"][source["active"]]
                    * (localcause[source["active"]] == code),
                    minlength=sizes,
                )
            )
        native_cause = (np.argmax(contribution, axis=0) + 1).reshape(shape)
        codes[data["active"] & ~child_core] = native_cause[data["active"] & ~child_core]
        codes[data["active"] & child_core & ~outer] = 14
        codes[data["active"] & coarse_faces & ~core] = 15
        codes[~data["active"]] = 6
        codes[data["ocean_fraction"] == 0] = 1
        donor = child_faces & outer
        outer_only = outer
        coarse_stages = [
            ("active", data["active"]),
            ("all native children core", child_core),
            ("known outer faces", coarse_faces),
            ("final coarse MUSCL core", core),
        ]
        coarse.extend(
            mask_rows(
                "coarse_0.5_" + h,
                data["latitude"],
                data["longitude"],
                data["area"],
                data["H"],
                data["active"],
                coarse_stages,
            )
        )
        for name, mask in [
            ("current_core", core),
            ("complete_native_faces_and_coarse_outer_faces", donor),
            ("all_known_coarse_outer_faces_upper_bound", outer_only),
            ("unknown_required_coarse_outer_faces", data["active"] & ~outer),
        ]:
            for row in mask_rows(
                "coarse_0.5_" + h,
                data["latitude"],
                data["longitude"],
                data["area"],
                data["H"],
                data["active"],
                [(name, mask)],
            ):
                recovery.append(row)
        clabels, prows = patches(
            data["active"] & ~core,
            codes,
            data["latitude"],
            data["longitude"],
            data["area"],
            data["ocean_fraction"] > 0,
            "coarse_0.5_" + h,
        )
        patch_rows.extend(prows)
        ndlabels, nprows = patches(
            source["active"] & ~geom["core"],
            localcause,
            source["latitude"],
            lon,
            source["area"],
            source["ocean"],
            "native_0.25_" + h,
        )
        patch_rows.extend(nprows)
        for name, desc in [("native", source), ("coarse", data)]:
            counts, opens, fields, grid = boundary_summary(
                desc, source if name == "coarse" else None
            )
            face_rows.extend({"geometry": name + "_" + h, **r} for r in counts)
            open_rows.extend({"geometry": name + "_" + h, **r} for r in opens)
            fds = xr.Dataset(
                {
                    "east_category": (
                        ("latitude", "longitude"),
                        fields["east_face_category"],
                    ),
                    "south_category": (
                        ("south_row", "longitude"),
                        fields["south_face_category"],
                    ),
                },
                coords={
                    "latitude": desc["latitude"],
                    "longitude": desc["longitude"],
                    "south_row": desc["latitude"][:-1],
                },
                attrs={
                    "categories": "0 irrelevant;1 supported internal;2 coastline;4 unknown missing/active-domain face;5 known supported open;6 unsupported/unapplied. Geographic outer edges separately counted; flux of unknown faces is not zero."
                },
            )
            for key in [
                "open_outside",
                "open_native_left",
                "open_native_right",
                "open_face_latitude",
                "open_face_longitude",
                "open_outward_m3_s",
                "open_geometric_length_m",
                "open_known_native_wet_length_m",
            ]:
                fds[key] = ("open_face", fields[key])
            if name == "coarse":
                outside = fields["open_outside"]
                fds["open_outside_has_complete_known_faces"] = (
                    "open_face",
                    outer.ravel()[outside].astype("i1"),
                )
                fds["open_outside_patch_id"] = ("open_face", clabels.ravel()[outside])
                yy, xx = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
                missing = data["active"] & ~child_vector
                if missing.any():
                    tree = cKDTree(xyz(yy[missing], xx[missing]))
                    distance = tree.query(
                        xyz(fields["open_face_latitude"], fields["open_face_longitude"])
                    )[0]
                    fds["distance_to_unknown_vector_km"] = (
                        "open_face",
                        2 * 6371 * np.arcsin(np.clip(distance / 2, 0, 1)),
                    )
                t = item["baseline"].sst_anomaly.values[0].ravel()[grid.active]
                boundary = np.zeros(grid.open.sum())
                q = grid.reconstructed_faces(t, (boundary,))
                a, b = temperature_forms(grid, t, q, 0.0)
                normal = max(float(abs(a).sum()), float(abs(b).sum()), 1.0)
                identity.append(
                    {
                        "hemisphere": h,
                        "maximum_algebra_difference_K_m3_s": float(abs(a - b).max()),
                        "global_algebra_relative": float(abs(a - b).sum() / normal),
                        "shared_face_cancellation_K_m3_s": float(
                            (grid.flux[~grid.open] * q[~grid.open]).sum()
                            + (-grid.flux[~grid.open] * q[~grid.open]).sum()
                        ),
                        "open_volume_residual_m3_s": float(
                            grid.divergence.sum() - grid.outward.sum()
                        ),
                        "outside_complete_face_fraction": float(
                            np.mean(outer.ravel()[outside])
                        ),
                        "paired_up_m3_s": float(np.maximum(grid.divergence, 0).sum()),
                        "paired_down_m3_s": float(
                            np.maximum(-grid.divergence, 0).sum()
                        ),
                    }
                )
            fds.to_netcdf(
                folder / f"{name}_{h}_faces.nc",
                encoding={k: {"zlib": True, "complevel": 4} for k in fds.data_vars},
            )
        ds = xr.Dataset(
            {
                k: (("latitude", "longitude"), v.astype("i1"))
                for k, v in [
                    ("active", data["active"]),
                    ("core", core),
                    ("all_child_core", child_core),
                    ("all_child_faces", child_faces),
                    ("all_child_vector", child_vector),
                    ("known_outer_faces", outer),
                    ("donor_candidate", donor),
                    ("cause", codes),
                ]
            },
            coords={"latitude": data["latitude"], "longitude": data["longitude"]},
            attrs={
                "cause_codes": json.dumps(CAUSES),
                "candidate_status": "Offline upper bounds only; no activated cells or reconstructed velocities; incoming/outgoing tracer and vertical budgets must be addressed before adoption.",
            },
        )
        ds["area"] = (("latitude", "longitude"), data["area"])
        ds["H"] = (("latitude", "longitude"), data["H"])
        ds["unsupported_patch_id"] = (("latitude", "longitude"), clabels)
        ds.to_netcdf(
            folder / f"coarse_{h}_masks.nc",
            encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
        )
    stages.extend(
        [
            ("native complete known faces", native_faces),
            ("native MUSCL core", native_core),
        ]
    )
    rows = mask_rows("native_0.25", lat, lon, area, H, active, stages)
    masks = {
        "physical_land": ~ocean,
        "excluded_tropics": ocean & ~extra,
        "missing_H": ocean & extra & ~hvalid,
        "missing_regression": ocean & extra & ~reg,
        "missing_initialization": ocean & extra & ~initial,
        "active": active,
        "MDT_nearest_supported": raw,
        "geostrophic_derivative_nearest_supported": derivative,
        "geostrophic_interpolated_supported": geo,
        "Ekman_supported": ek,
        "native_vector": native_vector,
        "native_faces": native_faces,
        "native_core": native_core,
        "cause": cause,
    }
    ds = xr.Dataset(
        {k: (("latitude", "longitude"), v.astype("i1")) for k, v in masks.items()},
        coords={"latitude": lat, "longitude": lon},
        attrs={
            "cause_codes": json.dumps(CAUSES),
            "attribution": "Sequential first failure; individual flags overlap. MDT raw/derivative stages use nearest original source centre within source latitude span; interpolation loss is actual strict positive-corner field support. Source neighbours may themselves lack MDT, so interpolation losses are not all freely recoverable.",
            "model_area_radius_m": 6371229.0,
            "face_length_radius_m": 6371000.0,
        },
    )
    ds["area"] = (("latitude", "longitude"), area)
    ds["H"] = (("latitude", "longitude"), H)
    ds.to_netcdf(
        folder / "native_masks.nc",
        encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
    )
    write_csv(folder / "waterfall.csv", rows + coarse)
    write_csv(folder / "patches.csv", patch_rows)
    write_csv(folder / "face_categories.csv", face_rows)
    write_csv(folder / "open_boundaries.csv", open_rows)
    write_csv(folder / "recovery_bounds.csv", recovery)
    write_json(folder / "instantaneous_identity.json", identity)
    write_json(
        folder / "definitions.json",
        {
            "cause_codes": CAUSES,
            "area": "Actual model spherical binary-ocean cell footprints; coarse area/volume are sums over active native children. No Cesium/display weighting. Partial coastal coarse faces have full geometric face lengths; not a measured shoreline or resolved wet-aperture length.",
            "coverage_recovery": "Complete-native-face donor candidate is a known-data bound; outer-face-only count is more optimistic and may contain unresolved internal support. Neither is activated.",
            "patch_connectivity": "Four-neighbour, cyclic longitude; no north/south wrap; minimal circular longitude arc, not naive longitude extrema.",
            "source_grid": {
                "latitude_min": float(slat.min()),
                "latitude_max": float(slat.max()),
                "resolution_degrees": float(abs(slat[1] - slat[0])),
            },
        },
    )
    return folder
