"""Bounded regional preparation and paired-support comparisons for V01-F."""

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import spherical_divergence
from ssta_model.analysis.circulation_consistency import (
    AREA_RADIUS,
    DAY,
    RADIUS,
    TERMS,
    arrays,
    decomposition_statistics,
    divergence,
    face_midpoints,
)
from ssta_model.analysis.modern_circulation import domains, weighted_stats
from ssta_model.analysis.transport_coverage import wet_face_lengths
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import write_json
from ssta_model.data.preview import block_layout
from ssta_model.physics.masked_advection import neighbours, supported_geometry


def footprint_average(raw, lat, lon):
    """Strict spherical-area average of four source pixels tiling a target cell.

    Only the three regional, non-seam windows call this function. Source pixel
    bounds tile each 0.25-degree target footprint; no positive-weight gap fill.
    """
    slat, slon = raw.latitude.values, raw.longitude.values
    signed = (lon + 180) % 360 - 180
    iy, ix = np.searchsorted(slat, lat), np.searchsorted(slon, signed)
    np.testing.assert_allclose(slat[iy] - lat, 0.0625, atol=1e-10)
    np.testing.assert_allclose(slon[ix] - signed, 0.0625, atol=1e-10)
    low = np.cos(np.deg2rad(slat[iy - 1]))[:, None]
    high = np.cos(np.deg2rad(slat[iy]))[:, None]
    output = []
    for key in ["u", "v"]:
        a = raw[key].isel(time=0, latitude=iy - 1, longitude=ix - 1).values
        b = raw[key].isel(time=0, latitude=iy - 1, longitude=ix).values
        c = raw[key].isel(time=0, latitude=iy, longitude=ix - 1).values
        d = raw[key].isel(time=0, latitude=iy, longitude=ix).values
        output.append(((a + b) * low + (c + d) * high) / (2 * (low + high)))
    return output


def run(root, candidate, out, regions):
    folder = out / "supplement"
    folder.mkdir(exist_ok=False)
    paired = []
    transition_rows = []
    patch_rows = []
    remaps = []
    source_rows = []
    for h in ["north", "south"]:

        def read(name):
            with xr.open_dataset(out / "analysis" / name) as ds:
                return arrays(ds)

        native = {
            route: read(f"{route}_{h}_native_decomposition.nc")
            for route in ["reference", "supplied", "reconstructed"]
        }
        coarse = {
            route: read(f"{route}_{h}_coarse_decomposition.nc")
            for route in ["reference", "supplied", "reconstructed"]
        }
        for route in ["supplied", "reconstructed"]:
            for geometry, fields, reference in [
                ("native", native[route], native["reference"]),
                ("coarse", coarse[route], coarse["reference"]),
            ]:
                with xr.open_dataset(
                    candidate / f"{route}_{h}_native.nc"
                    if geometry == "native"
                    else candidate
                    / f"{'E1' if route == 'supplied' else 'Reconstructed'}_{h}_coarse.nc"
                ) as ds:
                    data = arrays(ds)
                # Pair both reference and candidate on the identical mask.
                common = np.isfinite(fields["D_total"] + reference["D_total"])
                for region, mask in regions(
                    data, np.zeros(data["active"].shape)
                ).items():
                    if region == "Antarctic coastal":
                        continue
                    use = common & mask
                    old = decomposition_statistics(reference, data["area"], use)
                    new = decomposition_statistics(fields, data["area"], use)
                    if not use.any():
                        continue
                    paired.append(
                        {
                            "route": route,
                            "hemisphere": h,
                            "geometry": geometry,
                            "region": region,
                            "population": "identical_complete_face_support",
                            "reference": old,
                            "candidate": new,
                            "change_component_second_moments_m2_s2": (
                                np.array(new["second_moment_matrix_m2_s2"])
                                - np.array(old["second_moment_matrix_m2_s2"])
                            ).tolist(),
                        }
                    )
        # Exact E1/E3 operational-mask populations, rather than treating all
        # relaxed decomposition support as the existing production-style core.
        for name in ["E1", "E3"]:
            with xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds:
                data = arrays(ds)
            with xr.open_dataset(candidate / f"Reference_{h}_coarse.nc") as ds:
                old = arrays(ds)
            for region, mask in domains(data["latitude"], data["longitude"]).items():
                for population, use in [
                    ("common_reference_core", (data["core"] == 1) & (old["core"] == 1)),
                    ("new_core_vs_reference", (data["core"] == 1) & (old["core"] != 1)),
                    ("own_core", data["core"] == 1),
                ]:
                    paired.append(
                        {
                            "route": name,
                            "hemisphere": h,
                            "geometry": "coarse",
                            "region": region,
                            "population": population,
                            "reference": decomposition_statistics(
                                coarse["reference"], data["area"], use & mask
                            ),
                            "candidate": decomposition_statistics(
                                coarse["supplied"], data["area"], use & mask
                            ),
                        }
                    )
        with xr.open_dataset(candidate / f"supplied_{h}_native.nc") as ds:
            nd = arrays(ds)
        mapping, _, _, _ = block_layout(nd["latitude"], nd["longitude"], 2)
        for oldname, newname in [
            ("Reference", "E1"),
            ("E1", "E3"),
            ("Reference", "E3"),
        ]:
            with xr.open_dataset(candidate / f"{oldname}_{h}_coarse.nc") as ds:
                old = arrays(ds)
            with xr.open_dataset(candidate / f"{newname}_{h}_coarse.nc") as ds:
                new = arrays(ds)
            lengths = wet_face_lengths(
                {**nd, "ocean": nd["ocean"] == 1}, {**new, "native_mapping": mapping}
            )
            with xr.open_dataset(
                out / "analysis" / f"{oldname}_to_{newname}_{h}_transitions.nc"
            ) as ds:
                for key in ds.data_vars:
                    axis = key.split("_")[0]
                    use = ds[key].values == 1
                    yy, xx = face_midpoints(new, axis)
                    lat = (
                        new["latitude"]
                        if axis == "east"
                        else (new["latitude"][:-1] + new["latitude"][1:]) / 2
                    )
                    lon = (
                        new["longitude"] + 0.25 if axis == "east" else new["longitude"]
                    )
                    masks = domains(lat, lon)
                    masks["Canadian Arctic"] = (
                        (yy >= 65)
                        & (yy <= 85)
                        & (((xx + 180) % 360 - 180) >= -115)
                        & (((xx + 180) % 360 - 180) <= -60)
                    )
                    flux = new[axis] if axis == "east" else new[axis][:-1]
                    length = lengths[0] if axis == "east" else lengths[1][:-1]
                    for region, mask in masks.items():
                        chosen = use & mask
                        transition_rows.append(
                            {
                                "comparison": oldname + "_to_" + newname,
                                "hemisphere": h,
                                "region": region,
                                "transition": key,
                                "faces": int(chosen.sum()),
                                "wet_length_km": float(length[chosen].sum() / 1000),
                                "absolute_Sv": float(abs(flux[chosen]).sum() / 1e6),
                            }
                        )
        for name in ["E1", "E3"]:
            with xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds:
                data = arrays(ds)
            with xr.open_dataset(out / "analysis" / f"{name}_{h}_risk.nc") as ds:
                risk = arrays(ds)
            for threshold in [3, 7, 30, 90]:
                labels = risk[f"short_{threshold}_days_patch"]
                for label in range(1, int(labels.max()) + 1):
                    use = labels == label
                    ys, xs = np.where(use)
                    patch_rows.append(
                        {
                            "configuration": name,
                            "hemisphere": h,
                            "threshold_days": threshold,
                            "patch": label,
                            "cells": int(use.sum()),
                            "area_m2": float(data["area"][use].sum()),
                            "up_Sv": float(data["up_m3_s"][use].sum() / 1e6),
                            "south": float(data["latitude"][ys].min()),
                            "north": float(data["latitude"][ys].max()),
                            "longitudes_degrees_east_min": float(
                                data["longitude"][xs].min()
                            ),
                            "longitudes_degrees_east_max": float(
                                data["longitude"][xs].max()
                            ),
                            "longitude_note": "Component membership is periodic; extrema are centre coordinate labels, not a filled non-wrapping extent",
                        }
                    )
    # Source-grid beta relation versus native-remapped evidence: existing
    # reconstructed fields are reused, never reconstructed or fitted again.
    with (
        xr.open_dataset(root / "data/raw/mdt_cnes_cls22_global.nc") as raw,
        xr.open_dataset(candidate / "source_derivation_and_availability.nc") as rec,
    ):
        lat, lon = raw.latitude.values.astype(float), raw.longitude.values.astype(float)
        phi = np.deg2rad(lat)[:, None]
        area = np.broadcast_to(
            AREA_RADIUS**2
            * np.deg2rad(0.125)
            * 2
            * np.sin(np.deg2rad(0.125 / 2))
            * np.cos(phi),
            (len(lat), len(lon)),
        )
        supplied = (raw.u.values[0], raw.v.values[0])
        reconstructed = (rec.u_reconstructed.values, rec.v_reconstructed.values)
        safe = np.isfinite(
            supplied[0] + supplied[1] + reconstructed[0] + reconstructed[1]
        )
        for _ in range(4):
            safe &= np.logical_and.reduce(neighbours(safe, False))
        safe &= (abs(lat[:, None]) >= 20) & (abs(lat[:, None]) < 80)
        for route, (u, v) in [("supplied", supplied), ("reconstructed", reconstructed)]:
            actual = spherical_divergence(u, v, lat, lon) * (RADIUS / AREA_RADIUS) ** 2
            with np.errstate(divide="ignore", invalid="ignore"):
                expected = (
                    -np.cos(phi)
                    / (RADIUS * np.sin(phi))
                    * v
                    * (RADIUS / AREA_RADIUS) ** 2
                )
            for region, mask in domains(lat, lon).items():
                source_rows.append(
                    {
                        "route": route,
                        "region": region,
                        "population": "source_common_four_ring_safe_20_to_80",
                        "actual_s_1": weighted_stats(actual, area, safe & mask),
                        "beta_s_1": weighted_stats(expected, area, safe & mask),
                        "residual_s_1": weighted_stats(
                            actual - expected, area, safe & mask
                        ),
                    }
                )
        with xr.open_dataset(
            root / "data/processed/mean_circulation_era5_1979_2025.nc"
        ) as wind:
            for label, h, cy, cx in [
                ("Canadian Arctic", "north", 78.0, 269.5),
                ("Gulf Stream", "north", 36.125, 286.125),
                ("Antarctic coast", "south", -76.25, 307.5),
            ]:
                with xr.open_dataset(candidate / f"supplied_{h}_native.nc") as ds:
                    data = arrays(ds)
                yy, xx = np.meshgrid(data["latitude"], data["longitude"], indexing="ij")
                yids = np.flatnonzero(abs(data["latitude"] - cy) <= 2)
                xids = np.flatnonzero(
                    abs((data["longitude"] - cx + 180) % 360 - 180) <= 2
                )
                u, v = footprint_average(
                    raw, data["latitude"][yids], data["longitude"][xids]
                )
                ua, va = data["u_geo"].copy(), data["v_geo"].copy()
                ua[np.ix_(yids, xids)] = np.where(
                    data["ocean"][np.ix_(yids, xids)] == 1, u, np.nan
                )
                va[np.ix_(yids, xids)] = np.where(
                    data["ocean"][np.ix_(yids, xids)] == 1, v, np.nan
                )
                ids = (
                    np.flatnonzero(wind.latitude.values >= 20)
                    if h == "north"
                    else np.flatnonzero(wind.latitude.values <= -20)
                )
                geom = supported_geometry(
                    data["latitude"],
                    data["area"],
                    data["H"],
                    ua + wind.u_Ek.values[ids],
                    va + wind.v_Ek.values[ids],
                    data["ocean"] == 1,
                    data["active"] == 1,
                )
                np.testing.assert_array_equal(geom["faces"], data["faces"] == 1)
                d = divergence(geom["east"], geom["south"])
                lam = np.maximum(d, 0) / (data["area"] * data["H"])
                # Evaluate well inside the modified window; no artefact from
                # joining modified and unchanged velocities enters this mask.
                use = (
                    (abs(yy - cy) <= 1)
                    & (abs((xx - cx + 180) % 360 - 180) <= 1)
                    & (data["faces"] == 1)
                )
                row = {
                    "region": label,
                    "hemisphere": h,
                    "common_cells": int(use.sum()),
                    "common_area_m2": float(data["area"][use].sum()),
                    "coverage_change_cells": 0,
                    "velocity_vector_change_m_s": weighted_stats(
                        np.hypot(ua - data["u_geo"], va - data["v_geo"]),
                        data["area"],
                        use,
                    ),
                    "signed_D_change_m3_s": weighted_stats(
                        d - data["divergence_m3_s"], data["area"], use
                    ),
                    "lambda_change_s_1": weighted_stats(
                        lam - data["lambda"], data["area"], use
                    ),
                    "reference_min_tau_days": float(
                        1 / np.nanmax(data["lambda"][use]) / DAY
                    ),
                    "footprint_min_tau_days": float(1 / np.nanmax(lam[use]) / DAY),
                }
                remaps.append(row)
                crop = {
                    "latitude": data["latitude"][yids],
                    "longitude": data["longitude"][xids],
                }
                changes = {
                    "u_point": data["u_geo"],
                    "v_point": data["v_geo"],
                    "u_footprint": ua,
                    "v_footprint": va,
                    "D_point": data["divergence_m3_s"],
                    "D_footprint": d,
                    "lambda_point": data["lambda"],
                    "lambda_footprint": lam,
                    "east_face_change": geom["east"] - data["east"],
                    "south_face_change": geom["south"] - data["south"],
                }
                ds = xr.Dataset(
                    {
                        k: (("latitude", "longitude"), v[np.ix_(yids, xids)])
                        for k, v in changes.items()
                    },
                    coords=crop,
                    attrs={
                        "status": "Bounded diagnostic only; source pixels spherical-area averaged with H constant within each native model cell; same original wet mask and strict support. Evaluate centre +/-1 degree only; no source-scale bathymetry/H invented."
                    },
                )
                for key in ds:
                    ds[key].attrs["units"] = (
                        "m s-1"
                        if key.startswith(("u_", "v_"))
                        else "s-1"
                        if key.startswith("lambda")
                        else "m3 s-1"
                    )
                ds.to_netcdf(
                    folder / f"{h}_{label.replace(' ', '_')}_footprint_sensitivity.nc"
                )
    write_json(folder / "paired_decomposition_comparisons.json", paired)
    write_csv(folder / "boundary_transition_regions.csv", transition_rows)
    write_csv(folder / "short_timescale_patches.csv", patch_rows)
    write_json(folder / "source_geostrophic_consistency.json", source_rows)
    write_json(folder / "regional_remapping_sensitivity.json", remaps)
    return folder


def component_extrema(candidate, out):
    """Locations of signed extrema, supplementing the distribution tables."""
    path = out / "supplement/component_extrema.csv"
    if path.exists():
        raise FileExistsError(path)
    rows = []
    for route, name in [
        ("reference", "Reference"),
        ("supplied", "E3"),
        ("reconstructed", "Reconstructed"),
    ]:
        for h in ["north", "south"]:
            for resolution in ["native", "coarse"]:
                with (
                    xr.open_dataset(
                        out / "analysis" / f"{route}_{h}_{resolution}_decomposition.nc"
                    ) as fields,
                    xr.open_dataset(
                        candidate / f"{route}_{h}_native.nc"
                        if resolution == "native"
                        else candidate / f"{name}_{h}_coarse.nc"
                    ) as data,
                ):
                    eligible = (
                        (data.supported.values == 1)
                        if resolution == "native"
                        else (data.core.values == 1)
                    )
                    for region, mask in domains(
                        data.latitude.values, data.longitude.values
                    ).items():
                        use = eligible & mask & np.isfinite(fields.S_total.values)
                        if not use.any():
                            continue
                        for term in TERMS + ["total"]:
                            f = fields["S_" + term].values
                            for sign in ["minimum", "maximum"]:
                                index = (
                                    int(np.argmin(np.where(use, f, np.inf)))
                                    if sign == "minimum"
                                    else int(np.argmax(np.where(use, f, -np.inf)))
                                )
                                y, x = np.unravel_index(index, f.shape)
                                rows.append(
                                    {
                                        "route": route,
                                        "hemisphere": h,
                                        "geometry": resolution,
                                        "region": region,
                                        "term": term,
                                        "extremum": sign,
                                        "row": y,
                                        "column": x,
                                        "latitude": float(data.latitude.values[y]),
                                        "longitude": float(
                                            (data.longitude.values[x] + 180) % 360 - 180
                                        ),
                                        "S_m_s": float(f[y, x]),
                                        "H_m": float(data.H.values[y, x]),
                                    }
                                )
    write_csv(path, rows)
    return path


def finish(root, candidate, out):
    """Coarse counterparts of the one regional sensitivity, not another route."""
    import json

    from ssta_model.analysis.circulation_consistency import coast_fields, write_maps

    folder = out / "supplement/coarse_and_coast"
    folder.mkdir(exist_ok=False)
    rows = []
    beta = []
    land_rows = []
    for h in ["north", "south"]:
        with xr.open_dataset(candidate / f"supplied_{h}_native.nc") as ds:
            data = arrays(ds)
        with xr.open_dataset(
            out / "analysis" / f"supplied_{h}_native_decomposition.nc"
        ) as ds:
            sf = arrays(ds)
        with xr.open_dataset(
            out / "analysis" / f"reconstructed_{h}_native_decomposition.nc"
        ) as ds:
            rf = arrays(ds)
        use = (sf["safe_interior"] == 1) & (rf["safe_interior"] == 1)
        for name, mask in domains(data["latitude"], data["longitude"]).items():
            beta.append(
                {
                    "hemisphere": h,
                    "region": name,
                    "supplied": weighted_stats(
                        sf["beta_residual"], data["area"], use & mask
                    ),
                    "reconstructed": weighted_stats(
                        rf["beta_residual"], data["area"], use & mask
                    ),
                }
            )
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as wind:
        for label, h, cy, cx in [
            ("Canadian Arctic", "north", 78.0, 269.5),
            ("Gulf Stream", "north", 36.125, 286.125),
            ("Antarctic coast", "south", -76.25, 307.5),
        ]:
            with xr.open_dataset(candidate / f"supplied_{h}_native.nc") as ds:
                data = arrays(ds)
            with xr.open_dataset(candidate / f"E3_{h}_coarse.nc") as ds:
                coarse = arrays(ds)
            patch = xr.load_dataset(
                out
                / "supplement"
                / f"{h}_{label.replace(' ', '_')}_footprint_sensitivity.nc"
            )
            yids = np.flatnonzero(np.isin(data["latitude"], patch.latitude.values))
            xids = np.flatnonzero(np.isin(data["longitude"], patch.longitude.values))
            ua, va = data["u_geo"].copy(), data["v_geo"].copy()
            ua[np.ix_(yids, xids)] = patch.u_footprint.values
            va[np.ix_(yids, xids)] = patch.v_footprint.values
            ids = (
                np.flatnonzero(wind.latitude.values >= 20)
                if h == "north"
                else np.flatnonzero(wind.latitude.values <= -20)
            )
            alt = supported_geometry(
                data["latitude"],
                data["area"],
                data["H"],
                ua + wind.u_Ek.values[ids],
                va + wind.v_Ek.values[ids],
                data["ocean"] == 1,
                data["active"] == 1,
            )
            _, _, _, groups = block_layout(data["latitude"], data["longitude"], 2)
            east = np.stack(
                [alt["east"][group][:, 1::2].sum(axis=0) for group in groups]
            )
            south = np.stack(
                [alt["south"][group[-1]].reshape(-1, 2).sum(axis=1) for group in groups]
            )
            d = divergence(east, south)
            lam = np.maximum(d, 0) / (coarse["area"] * coarse["H"])
            np.testing.assert_array_equal(
                np.isfinite(east), np.isfinite(coarse["east"])
            )
            np.testing.assert_array_equal(
                np.isfinite(south), np.isfinite(coarse["south"])
            )
            yy, xx = np.meshgrid(coarse["latitude"], coarse["longitude"], indexing="ij")
            use = (
                (abs(yy - cy) < 1)
                & (abs((xx - cx + 180) % 360 - 180) < 1)
                & (coarse["core"] == 1)
            )
            row = {
                "region": label,
                "hemisphere": h,
                "common_E3_cells": int(use.sum()),
                "coarse_signed_D_change_m3_s": weighted_stats(
                    d - coarse["divergence_m3_s"], coarse["area"], use
                ),
                "coarse_lambda_change_s_1": weighted_stats(
                    lam - coarse["lambda"], coarse["area"], use
                ),
                "point_min_tau_days": float(1 / np.nanmax(coarse["lambda"][use]) / DAY),
                "footprint_min_tau_days": float(1 / np.nanmax(lam[use]) / DAY),
                "coarse_east_face_change_m3_s": weighted_stats(
                    east - coarse["east"], coarse["area"], use
                ),
                "coarse_south_face_change_m3_s": weighted_stats(
                    south - coarse["south"], coarse["area"], use
                ),
            }
            rows.append(row)
            sy = np.flatnonzero(abs(coarse["latitude"] - cy) <= 2)
            sx = np.flatnonzero(abs((coarse["longitude"] - cx + 180) % 360 - 180) <= 2)
            write_maps(
                folder / f"{label.replace(' ', '_')}_coarse.nc",
                {
                    "latitude": coarse["latitude"][sy],
                    "longitude": coarse["longitude"][sx],
                },
                {
                    "D_point": coarse["divergence_m3_s"][np.ix_(sy, sx)],
                    "D_footprint": d[np.ix_(sy, sx)],
                    "lambda_point": coarse["lambda"][np.ix_(sy, sx)],
                    "lambda_footprint": lam[np.ix_(sy, sx)],
                    "D_east_face_change": (east - coarse["east"])[np.ix_(sy, sx)],
                    "D_south_face_change": (south - coarse["south"])[np.ix_(sy, sx)],
                },
                {
                    "status": "Same single bounded footprint sensitivity as native crops; exact native outer-face sums; no candidate replacement"
                },
            )
            patch.close()
    locations = json.loads((out / "extremes/locations.json").read_text())
    for location in locations:
        label = location["case"]
        kind = location["geometry"]
        h = location["hemisphere"]
        y = location["row"]
        x = location["column"]
        if kind != "native":
            continue
        with xr.open_dataset(candidate / f"supplied_{h}_native.nc") as ds:
            data = arrays(ds)
        fields = coast_fields(data)
        normal = fields["land_normal_indicator"][y, x]
        land_rows.append(
            {
                "case": label,
                "land_orientation_bits": int(fields["land_orientation_bits"][y, x]),
                "one_sided_blocked_land_normal_indicator_m3_s": float(normal),
                "actual_wet_inflow_m3_s": float(fields["wet_inflow"][y, x]),
                "actual_wet_outflow_m3_s": float(fields["wet_outflow"][y, x]),
                "actual_D_m3_s": float(data["divergence_m3_s"][y, x]),
                "warning": "Indicator is H_i*v_i dot land-face normal times face length; not a known velocity in land or an allowed through-land boundary flux.",
            }
        )
    write_json(folder / "coarse_remapping_sensitivity.json", rows)
    write_json(folder / "paired_safe_native_beta_residuals.json", beta)
    write_json(folder / "extreme_blocked_normal_context.json", land_rows)
    write_json(
        folder / "execution.json",
        {
            "temperature_trajectories": 0,
            "regional_preparation_alternatives": 1,
            "regions": ["Canadian Arctic", "Gulf Stream", "Antarctic coast"],
            "source_support_unchanged": True,
            "relationship_to_primary_execution": "Primary analysis execution preceded this optional sensitivity. The earlier no-alternative statement describes that phase, not the completed assessment. All earlier evidence retained.",
        },
    )
    return folder
