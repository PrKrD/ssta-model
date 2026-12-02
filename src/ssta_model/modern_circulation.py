"""V01-E offline orchestration; never selects a candidate as a runtime source."""

import json
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import (
    periodic_geostrophy,
    strict_periodic_interpolation,
)
from ssta_model.analysis.modern_circulation import (
    configuration_diagnostics,
    coverage_rows,
    domains,
    geometry,
    missing_patches,
    save_fields,
    vector_comparison,
    weighted_stats,
)
from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.physics.ekman_mean_gradient import spherical_gradient
from ssta_model.transport_verification import verify as verify_v01

CONFIG = "configs/v01e_modern_circulation.toml"


def figures(root):
    from ssta_model.analysis.modern_circulation_figures import details, run

    _, candidate, out = paths(root)
    run(candidate, out)
    details(candidate, out)
    return out / "figures"


def completion(root):
    from ssta_model.analysis.modern_circulation import diagnostic_completion, gross_net

    _, candidate, out = paths(root)
    diagnostic_completion(Path(root), candidate, out)
    gross_net(candidate, out)
    return out / "diagnostic_completion"


def paths(root):
    root = Path(root)
    cfg = tomllib.loads((root / CONFIG).read_text())
    return cfg, root / cfg["candidate_directory"], root / cfg["assessment_directory"]


def prepare(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    if candidate.exists() or out.exists():
        raise FileExistsError("V01-E evidence/candidates exist; never overwrite")
    source = root / cfg["source"]
    if not source.is_file() or checksum(source) != cfg["source_sha256"]:
        raise ValueError("Exact supplied CNES-CLS22 source missing or changed")
    v01 = root / cfg["reference_directory"]
    result = verify_v01(root)
    records = json.loads((v01 / "preservation_before.json").read_text())
    records.update(
        {str(p.relative_to(root)): checksum(p) for p in v01.rglob("*") if p.is_file()}
    )
    records[cfg["source"]] = checksum(source)
    candidate.mkdir(parents=True, exist_ok=False)
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "preservation_before.json", records)
    write_json(
        out / "definition.json",
        {
            "configuration": cfg,
            "configuration_sha256": checksum(root / CONFIG),
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": code_records(root),
            "reference_read_only_verification": result,
            "constraints": "Offline only; no temperature simulation, source substitution, gap filling, production support or boundary change, or Cesium assets",
        },
    )
    return {"protected_files": len(records), "source_sha256": checksum(source)}


def inspect_source(source, out):
    with xr.open_dataset(source, decode_cf=False) as raw:
        metadata = {
            "path": str(source.resolve()),
            "bytes": source.stat().st_size,
            "sha256": checksum(source),
            "attributes": dict(raw.attrs),
            "variables": {
                k: {
                    "dimensions": list(v.dims),
                    "dtype": str(v.dtype),
                    "attributes": dict(v.attrs),
                }
                for k, v in raw.variables.items()
            },
        }
    with xr.open_dataset(source) as ds:
        ds = ds.load()
    assert ds.attrs["title"] == "MDT_CNES_CLS22" and ds.sizes["time"] == 1
    lat, lon = ds.latitude.values.astype(float), ds.longitude.values.astype(float)
    assert np.all(np.diff(lat) == 0.125) and np.all(np.diff(lon) == 0.125)
    assert ds.u.attrs["units"] == ds.v.attrs["units"] == "m/s"
    assert ds.mdt.attrs["units"] == "m"
    fields = {
        k: ds[k].values[0] for k in ["mdt", "u", "v", "err_mdt", "err_u", "err_v"]
    }
    area = np.broadcast_to(
        (
            6371229.0**2
            * np.deg2rad(0.125)
            * 2
            * np.sin(np.deg2rad(0.125 / 2))
            * np.cos(np.deg2rad(lat))
        )[:, None],
        fields["mdt"].shape,
    )
    metadata["finite_fields"] = {
        k: weighted_stats(v, area, np.ones(v.shape, bool)) for k, v in fields.items()
    }
    metadata["coordinate_extent"] = {
        "latitude": [float(lat.min()), float(lat.max())],
        "longitude": [float(lon.min()), float(lon.max())],
        "spacing_degrees": 0.125,
    }
    metadata["mask_interpretation"] = (
        "No separate land/ice mask supplied; finite MDT/velocity and fill masks are source availability, not an independent coastline. Original ERA5 ocean mask remains authoritative for this assessment."
    )
    metadata["uncertainty_limitation"] = (
        "err_u/err_v long names describe velocity errors but units are m in this exact file. Retained literally; not converted, calibrated or used for confidence intervals. Spatial covariance absent."
    )
    # Convert numpy attribute scalars/arrays without losing their recorded values.
    metadata = json.loads(
        json.dumps(metadata, default=lambda v: v.tolist()),
        parse_constant=lambda _: None,
    )
    metadata["json_encoding"] = (
        "Nonfinite numeric metadata (NaN fill for coordinates) represented as null; packed data fill/scale retained literally."
    )
    record = out / "source_inspection.json"
    if record.exists():
        assert json.loads(record.read_text()) == metadata
    else:
        write_json(record, metadata)
    return lat, lon, fields


def save_candidate(*args, **kwargs):
    """Resume only when saved fields equal recalculated fields; never overwrite."""
    return save_fields(*args, verify_existing=True, **kwargs)


def assess(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    if (out / "execution.json").exists():
        raise FileExistsError("Assessment complete; use read-only verification")
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    slat, slon, fields = inspect_source(root / cfg["source"], out)
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as ds:
        c = ds.load()
    context = load_context(root)
    rec_u, rec_v = periodic_geostrophy(fields["mdt"], slat, slon)
    source_area = np.broadcast_to(
        (
            6371229.0**2
            * np.deg2rad(0.125)
            * 2
            * np.sin(np.deg2rad(0.125 / 2))
            * np.cos(np.deg2rad(slat))
        )[:, None],
        rec_u.shape,
    )
    source_extratrop = np.broadcast_to(abs(slat[:, None]) >= 20, rec_u.shape)
    route_comparison = {
        "source_extratropical": vector_comparison(
            fields["u"], fields["v"], rec_u, rec_v, source_area, source_extratrop
        )
    }
    source_ds = xr.Dataset(
        {
            "u_reconstructed": (("latitude", "longitude"), rec_u),
            "v_reconstructed": (("latitude", "longitude"), rec_v),
            **{
                k + "_available": (
                    ("latitude", "longitude"),
                    np.isfinite(v).astype("i1"),
                )
                for k, v in fields.items()
            },
        },
        coords={"latitude": slat, "longitude": slon},
        attrs={
            "source_sha256": cfg["source_sha256"],
            "mask": "Availability only; no independent land mask supplied",
        },
    )
    for k in ["u_reconstructed", "v_reconstructed"]:
        source_ds[k].attrs["units"] = "m s-1"
    source_path = candidate / "source_derivation_and_availability.nc"
    if source_path.exists():
        with xr.open_dataset(source_path) as saved:
            xr.testing.assert_equal(saved, source_ds)
    else:
        source_ds.to_netcdf(
            source_path,
            encoding={k: {"zlib": True, "complevel": 4} for k in source_ds.data_vars},
        )
    remapped = {}
    for route, (u, v) in {
        "supplied": (fields["u"], fields["v"]),
        "reconstructed": (rec_u, rec_v),
    }.items():
        remapped[route] = tuple(
            strict_periodic_interpolation(
                f, slat, slon, c.latitude.values, c.longitude.values
            )
            for f in [u, v]
        )
        # Preserve source gaps and original represented land, even if a velocity
        # component were supplied across a missing-MDT cell.
        for f in remapped[route]:
            f[c.ocean.values != 1] = np.nan
    remapped["reference"] = (c.u_geo.values.copy(), c.v_geo.values.copy())
    physical, coverage, patch_table, face_table, open_table, extrema, comparisons = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    summary = {}
    candidate_data = {}
    for route, (u, v) in remapped.items():
        for h in ["north", "south"]:
            print(f"Preparing offline {route} {h}", flush=True)
            ids = (
                np.flatnonzero(c.latitude.values >= 20)
                if h == "north"
                else np.flatnonzero(c.latitude.values <= -20)
            )
            native, coarse = geometry(c, u, v, ids)
            native["geo_available"] = (
                np.isfinite(u[ids]) & np.isfinite(v[ids]) & native["active"]
            )
            geoextras = {
                "u_geo": u[ids],
                "v_geo": v[ids],
                "M_geo_x": native["H"] * u[ids],
                "M_geo_y": native["H"] * v[ids],
                "M_total_x": native["H"] * u[ids] + c.M_x.values[ids],
                "M_total_y": native["H"] * v[ids] + c.M_y.values[ids],
            }
            # Reconstruct the old pipeline exactly before interpreting new gains.
            if route == "reference":
                expected = context["hemispheres"][h]["data"]
                for key in [
                    "latitude",
                    "longitude",
                    "area",
                    "H",
                    "active",
                    "core",
                    "east",
                    "south",
                ]:
                    np.testing.assert_array_equal(coarse[key], expected[key])
                with xr.open_dataset(
                    root
                    / cfg["reference_directory"]
                    / "coverage"
                    / f"coarse_{h}_masks.nc"
                ) as old:
                    np.testing.assert_array_equal(
                        coarse["donor_candidate"], old.donor_candidate.values == 1
                    )
            coverage.extend(coverage_rows(route + " " + h, native, coarse))
            # Native gross exchange uses complete native faces, not only eroded core.
            desc = {**native, "core": native["faces"]}
            counts, opens, ff, nex, distance, rows = configuration_diagnostics(
                desc, None
            )
            save_candidate(
                candidate / f"{route}_{h}_native.nc",
                native,
                {**geoextras, **nex},
                {
                    "route": route,
                    "exchange_support": "complete native faces; gross native net-per-cell exchange",
                },
            )
            physical.extend(
                {"configuration": route + " native " + h, **r} for r in rows
            )
            # Common-support old/new velocity, depth-integrated and gradient metrics.
            for name, region in domains(
                native["latitude"], native["longitude"]
            ).items():
                use = native["active"] & region
                comp = vector_comparison(
                    u[ids],
                    v[ids],
                    c.u_geo.values[ids],
                    c.v_geo.values[ids],
                    native["area"],
                    use,
                )
                comparisons.append(
                    {
                        "route": route,
                        "hemisphere": h,
                        "region": name,
                        "quantity": "geostrophic_velocity",
                        **comp,
                    }
                )
                comparisons.append(
                    {
                        "route": route,
                        "hemisphere": h,
                        "region": name,
                        "quantity": "depth_integrated_geostrophic_transport_m2_s",
                        **vector_comparison(
                            native["H"] * u[ids],
                            native["H"] * v[ids],
                            native["H"] * c.u_geo.values[ids],
                            native["H"] * c.v_geo.values[ids],
                            native["area"],
                            use,
                            units="m2_s",
                        ),
                    }
                )
            candidate_data[(route, h)] = (native, coarse)
            for policy, corekey in [
                ("existing", "core"),
                ("relaxed", "donor_candidate"),
            ]:
                if route == "reconstructed" and policy == "relaxed":
                    continue
                name = {
                    ("reference", "existing"): "Reference",
                    ("reference", "relaxed"): "E2",
                    ("supplied", "existing"): "E1",
                    ("supplied", "relaxed"): "E3",
                }.get((route, policy), "Reconstructed")
                desc = {**coarse, "core": coarse[corekey]}
                counts, opens, ff, ex, distance, rows = configuration_diagnostics(
                    desc, native
                )
                yy, xx = np.meshgrid(desc["latitude"], desc["longitude"], indexing="ij")
                core = desc["core"]
                summary[name + " " + h] = {
                    "configuration": name,
                    "hemisphere": h,
                    "cells": int(core.sum()),
                    "area_m2": float(desc["area"][core].sum()),
                    "volume_m3": float((desc["area"] * desc["H"])[core].sum()),
                    "active_area_m2": float(desc["area"][desc["active"]].sum()),
                    "percent_active_area": float(
                        100 * desc["area"][core].sum() / desc["area"].sum()
                    ),
                    "volume_balance_residual_m3_s": ex["volume_balance_residual_m3_s"],
                    "open": opens[0],
                    "unknown_required_outer_cells": int(
                        (desc["active"] & ~desc["known_outer_faces"]).sum()
                    ),
                    "unknown_required_outer_area_m2": float(
                        desc["area"][desc["active"] & ~desc["known_outer_faces"]].sum()
                    ),
                }
                for r in rows:
                    region = domains(desc["latitude"], desc["longitude"])[r["region"]]
                    denominator = desc["area"][region & desc["active"]].sum()
                    r["percent_active_area"] = (
                        float(100 * desc["area"][region & core].sum() / denominator)
                        if denominator
                        else None
                    )
                    r["eligible_volume_m3"] = float(
                        (desc["area"] * desc["H"])[region & core].sum()
                    )
                physical.extend({"configuration": name + " " + h, **r} for r in rows)
                face_table.extend(
                    {"configuration": name, "hemisphere": h, **r} for r in counts
                )
                open_table.extend(
                    {"configuration": name, "hemisphere": h, **r} for r in opens
                )
                for r in missing_patches(desc)[:30]:
                    patch_table.append({"configuration": name, "hemisphere": h, **r})
                extra = {k: val for k, val in ex.items() if isinstance(val, np.ndarray)}
                extra["distance_to_open_face_km"] = distance
                save_candidate(
                    candidate / f"{name}_{h}_coarse.nc",
                    desc,
                    extra,
                    {"configuration": name},
                )
                fds = xr.Dataset(
                    {k: ("open_face", ff[k]) for k in ff if k.startswith("open_")},
                    attrs={
                        "orientation": "open_outward_m3_s outward from eligible core; unknown faces not zero",
                        "status": "Offline topology, no tracer or boundary prescription",
                    },
                )
                for k in fds:
                    fds[k].attrs["units"] = (
                        "m3 s-1"
                        if k.endswith("m3_s")
                        else "degrees_north"
                        if k.endswith("latitude")
                        else "degrees_east"
                        if k.endswith("longitude")
                        else "m"
                        if k.endswith("_m")
                        else "1"
                    )
                face_path = candidate / f"{name}_{h}_open_faces.nc"
                if face_path.exists():
                    with xr.open_dataset(face_path) as saved:
                        xr.testing.assert_equal(saved, fds)
                else:
                    fds.to_netcdf(face_path)
                if name in ["Reference", "E1", "E3", "Reconstructed"]:
                    regular = abs(desc["latitude"]) != 90
                    hx, hy = spherical_gradient(
                        desc["H"][regular],
                        desc["latitude"][regular],
                        desc["longitude"],
                        (desc["ocean_fraction"] > 0)[regular],
                    )
                    hslope = np.full(core.shape, np.nan)
                    hslope[regular] = np.hypot(hx, hy)
                    for key in ["lambda", "S_u"]:
                        values = ex[key]
                        idx = np.flatnonzero(np.isfinite(values))
                        order = idx[np.argsort(abs(values.ravel()[idx]))[-10:][::-1]]
                        for i in order:
                            y, x = np.unravel_index(i, core.shape)
                            extrema.append(
                                {
                                    "configuration": name,
                                    "hemisphere": h,
                                    "field": key,
                                    "latitude": float(yy[y, x]),
                                    "longitude": float((xx[y, x] + 180) % 360 - 180),
                                    "value": float(values[y, x]),
                                    "H_m": float(desc["H"][y, x]),
                                    "H_slope_m_m": float(hslope[y, x])
                                    if np.isfinite(hslope[y, x])
                                    else None,
                                    "distance_to_open_face_km": float(distance[y, x]),
                                    "boundary_adjacent": bool(
                                        ex["boundary_adjacent"][y, x]
                                    ),
                                    "D_m3_s": float(ex["divergence_m3_s"][y, x]),
                                }
                            )
    for h in ["north", "south"]:
        oldn, oldc = candidate_data[("reference", h)]
        newn, newc = candidate_data[("supplied", h)]
        for policy, key in [("existing", "core"), ("relaxed", "donor_candidate")]:
            both = oldc[key] & newc[key]
            newonly, oldonly = newc[key] & ~oldc[key], oldc[key] & ~newc[key]
            categories = np.zeros(both.shape, "i1")
            categories[oldc["active"]] = 4
            categories[both] = 1
            categories[newonly] = 2
            categories[oldonly] = 3
            if policy == "existing":
                categories[newc["donor_candidate"] & ~newc["core"] & ~oldc["core"]] = 5
            save_candidate(
                candidate / f"coverage_change_{policy}_{h}.nc",
                newc,
                {"coverage_category": categories},
                {
                    "categories": "0 inactive;1 both;2 CNES only;3 Maximenko only;4 neither;5 additional relaxed CNES eligibility (existing-policy map only)"
                },
            )
            summary["changes " + policy + " " + h] = {
                "gained_area_m2": float(newc["area"][newonly].sum()),
                "lost_area_m2": float(oldc["area"][oldonly].sum()),
                "both_area_m2": float(oldc["area"][both].sum()),
            }
        route_comparison[h] = vector_comparison(
            remapped["supplied"][0],
            remapped["supplied"][1],
            remapped["reconstructed"][0],
            remapped["reconstructed"][1],
            c.model_cell_area.values,
            (c.model_active.values == 1)
            & (
                (c.latitude.values[:, None] > 0)
                if h == "north"
                else (c.latitude.values[:, None] < 0)
            ),
        )
        # Individual shared-face comparisons: same faces, finite in both. No
        # area weighting is assigned to faces; report unweighted flux differences.
        for route in ["supplied", "reconstructed"]:
            nn, nc = candidate_data[(route, h)]
            for resolution, a, b in [("native", nn, oldn), ("coarse", nc, oldc)]:
                for axis in ["east", "south"]:
                    use = np.isfinite(a[axis]) & np.isfinite(b[axis])
                    delta = a[axis][use] - b[axis][use]
                    comparisons.append(
                        {
                            "route": route,
                            "hemisphere": h,
                            "region": "Global",
                            "quantity": resolution + "_" + axis + "_face_m3_s",
                            "cells": int(use.sum()),
                            "unweighted_rms_difference_m3_s": float(
                                np.sqrt(np.mean(delta**2))
                            ),
                            "maximum_absolute_difference_m3_s": float(abs(delta).max()),
                        }
                    )
        # Same coarse-cell exchange comparison; native gross and coarse net are
        # deliberately kept in separate files/statistics.
        with (
            xr.open_dataset(candidate / f"Reference_{h}_coarse.nc") as a,
            xr.open_dataset(candidate / f"E1_{h}_coarse.nc") as b,
        ):
            common = (a.core.values == 1) & (b.core.values == 1)
            for name, region in domains(a.latitude.values, a.longitude.values).items():
                for key in ["divergence_m3_s", "S_u", "lambda"]:
                    comparisons.append(
                        {
                            "route": "supplied",
                            "hemisphere": h,
                            "region": name,
                            "quantity": "common_coarse_" + key,
                            **weighted_stats(
                                b[key].values - a[key].values,
                                a.area.values,
                                common & region,
                            ),
                        }
                    )
    write_json(out / "route_comparison.json", route_comparison)
    write_json(out / "summary.json", summary)
    write_json(out / "physical_diagnostics.json", physical)
    write_json(out / "current_comparisons.json", comparisons)
    write_csv(out / "coverage.csv", coverage)
    write_csv(out / "missing_patches.csv", patch_table)
    write_csv(out / "face_categories.csv", face_table)
    write_csv(out / "open_boundaries.csv", open_table)
    write_csv(out / "exchange_extremes.csv", extrema)
    verify_records(root, before)
    write_json(
        out / "execution.json",
        {
            "code_sha256": code_records(root),
            "source_sha256": cfg["source_sha256"],
            "configuration_sha256": checksum(root / CONFIG),
            "temperature_simulations": 0,
            "preservation_files_unchanged": len(before),
        },
    )
    return {
        "candidate_files": len(list(candidate.glob("*.nc"))),
        "preserved_files": len(before),
    }


def verify(root):
    root = Path(root)
    cfg, candidate, out = paths(root)
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    summary = json.loads((out / "summary.json").read_text())
    for name in ["Reference", "E1", "E2", "E3", "Reconstructed"]:
        for h in ["north", "south"]:
            with xr.open_dataset(candidate / f"{name}_{h}_coarse.nc") as ds:
                core = ds.core.values == 1
                assert core.any()
                for key in ["east", "south", "S_u", "lambda", "divergence_m3_s"]:
                    assert np.isfinite(ds[key].values[core]).all()
                d = ds.divergence_m3_s.values[core]
                east, south = ds.east.values, ds.south.values
                north = np.r_[np.full_like(south[:1], np.nan), south[:-1]]
                independently_assembled = east - np.roll(east, 1, 1) + south - north
                np.testing.assert_allclose(
                    d, independently_assembled[core], rtol=1e-10, atol=1e-7
                )
                np.testing.assert_array_equal(
                    d, ds.up_m3_s.values[core] - ds.down_m3_s.values[core]
                )
                np.testing.assert_allclose(
                    ds.S_u.values[core], -d / ds.area.values[core], rtol=1e-14
                )
                np.testing.assert_allclose(
                    ds["lambda"].values[core],
                    ds.up_m3_s.values[core]
                    / (ds.area.values[core] * ds.H.values[core]),
                    rtol=1e-14,
                )
                if name in ["E2", "E3"]:
                    assert np.all(ds.all_child_faces.values[core] == 1) and np.all(
                        ds.known_outer_faces.values[core] == 1
                    )
                with xr.open_dataset(candidate / f"{name}_{h}_open_faces.nc") as faces:
                    residual = float(d.sum() - faces.open_outward_m3_s.values.sum())
                    scale = max(
                        float(abs(d).sum()),
                        float(abs(faces.open_outward_m3_s.values).sum()),
                        1,
                    )
                    assert abs(residual) / scale < 1e-12
                assert (
                    abs(
                        residual
                        - summary[name + " " + h]["volume_balance_residual_m3_s"]
                    )
                    < 1e-5
                )
    with xr.open_dataset(
        root / "data/processed/mean_circulation_era5_1979_2025.nc"
    ) as original:
        for route in ["reference", "supplied", "reconstructed"]:
            for h in ["north", "south"]:
                ids = (
                    np.flatnonzero(original.latitude.values >= 20)
                    if h == "north"
                    else np.flatnonzero(original.latitude.values <= -20)
                )
                with xr.open_dataset(candidate / f"{route}_{h}_native.nc") as ds:
                    for key, original_key in [
                        ("H", "H"),
                        ("area", "model_cell_area"),
                        ("ocean", "ocean"),
                        ("active", "model_active"),
                    ]:
                        np.testing.assert_array_equal(
                            ds[key].values, original[original_key].values[ids]
                        )
                    use = ds.supported.values == 1
                    np.testing.assert_array_equal(
                        ds.divergence_m3_s.values[use],
                        ds.up_m3_s.values[use] - ds.down_m3_s.values[use],
                    )
    for family in range(1, 7):
        assert list((out / "figures").glob(f"{family:02d}_*.png"))
    assert (out / "diagnostic_completion/units_corrections.json").is_file()
    provenance = out / "provenance.json"
    if provenance.exists():
        verify_records(root, json.loads(provenance.read_text())["products"])
    return {
        "preserved_files_unchanged": len(before),
        "configurations_verified": 5,
        "temperature_simulations": 0,
    }
