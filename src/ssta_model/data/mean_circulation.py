"""Offline native ERA5 circulation preparation, never imported by the SST solver."""

import hashlib
import json
import os
import platform
import subprocess
import tempfile
import tomllib
from pathlib import Path

import numpy as np
import scipy
import xarray as xr
from scipy.ndimage import label

from ssta_model.analysis.circulation import (
    OMEGA,
    RADIUS,
    ekman_pumping,
    finite_volume_subduction,
    periodic_geostrophy,
    strict_periodic_interpolation,
    subduction,
)
from ssta_model.analysis.mean_stress_verification import fingerprint
from ssta_model.data.model_inputs import spherical_cell_areas
from ssta_model.data.runtime import initial_temperature, load_hemisphere
from ssta_model.paths import partner_root

RHO = 1025.0
CP = 3990.0


def obduction_damping(su, h):
    """Stationary zero-subsurface-anomaly closure; missing is never zero damping."""
    su, h = np.broadcast_arrays(np.asarray(su, dtype=float), np.asarray(h, dtype=float))
    valid = np.isfinite(su) & np.isfinite(h) & (h > 0)
    lam = np.full(su.shape, np.nan)
    np.divide(np.maximum(-su, 0), h, out=lam, where=valid)
    timescale = np.full(su.shape, np.nan)
    np.divide(1, lam, out=timescale, where=valid & (lam > 0))
    return lam, timescale


def connected_budgets(rate, area, faces):
    """Independent supported-component volume/face budgets, with periodic joining."""
    rate, area = np.asarray(rate), np.asarray(area)
    supported = np.isfinite(rate)
    labels, n = label(supported)  # 4-neighbour connectivity
    parent = np.arange(n + 1)

    def root(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for a, b in zip(labels[:, 0], labels[:, -1], strict=True):
        if a and b:
            parent[root(b)] = root(a)
    for k in range(1, n + 1):
        parent[k] = root(k)
    labels = parent[labels]
    fe, fn = faces
    outward = np.zeros(n + 1)
    absolute = np.zeros(n + 1)
    for left, right, flux in [
        (labels, np.roll(labels, -1, axis=1), fe),
        (np.pad(labels, ((1, 0), (0, 0))), np.pad(labels, ((0, 1), (0, 0))), fn),
    ]:
        boundary = left != right
        for owner, sign in [(left, 1), (right, -1)]:
            use = boundary & (owner > 0)
            if not np.isfinite(flux[use]).all():
                raise ValueError("Supported region has an unknown boundary face")
            outward += np.bincount(
                owner[use], weights=sign * flux[use], minlength=n + 1
            )
            absolute += np.bincount(owner[use], weights=abs(flux[use]), minlength=n + 1)
    integral = np.bincount(
        labels[supported], weights=(rate * area)[supported], minlength=n + 1
    )
    count = np.bincount(labels.ravel(), minlength=n + 1)
    records = []
    for k in np.unique(labels[supported]):
        residual = integral[k] + outward[k]
        tolerance = 1e-7 + 1e-12 * absolute[k]
        records.append(
            {
                "region": int(k),
                "cells": int(count[k]),
                "integral_m3_s": float(integral[k]),
                "outward_m3_s": float(outward[k]),
                "absolute_boundary_flux_m3_s": float(absolute[k]),
                "residual_m3_s": float(residual),
                "tolerance_m3_s": float(tolerance),
            }
        )
        if abs(residual) > tolerance:
            raise ValueError("Connected-region transport budget does not close")
    return labels, records


def wind_climatology(source):
    """Equal-month 1979–2025 rates, reading source-aligned spatial tiles."""
    with xr.open_dataset(source) as d:
        selected = d.sel(valid_time=slice("1979-01-01", "2025-12-31"))
        dates = selected.valid_time.values.astype("datetime64[M]")
        expected = np.arange(np.datetime64("1979-01"), np.datetime64("2026-01"))
        if not np.array_equal(dates, expected):
            raise ValueError(
                "Require complete unique January 1979–December 2025 coverage"
            )
        means = []
        for var, pid in [("avg_iews", 235041), ("avg_inss", 235042)]:
            a = selected[var]
            if a.attrs.get("units") != "N m**-2" or a.attrs.get("GRIB_paramId") != pid:
                raise ValueError("Require original ERA5 mean-rate stresses in N/m²")
            if (
                a.attrs.get("GRIB_dataType") != "fc"
                or a.attrs.get("GRIB_stepType") != "avgad"
            ):
                raise ValueError("Unexpected mean-rate forecast processing")
            mean = np.full(a.shape[1:], np.nan)
            for south in range(0, a.shape[1], 121):
                ys = slice(south, min(south + 121, a.shape[1]))
                for west in range(0, a.shape[2], 240):
                    xs = slice(west, min(west + 240, a.shape[2]))
                    chunk = a.isel(latitude=ys, longitude=xs).values
                    valid = np.isfinite(chunk).all(axis=0)
                    mean[ys, xs] = np.where(
                        valid, chunk.mean(axis=0, dtype=np.float64), np.nan
                    )
            means.append(mean)
            print(f"Prepared {var}: 564 equal-weight months", flush=True)
        meta = {
            "variables": {k: dict(selected[k].attrs) for k in ["avg_iews", "avg_inss"]},
            "attributes": dict(d.attrs),
            "first_month": str(dates[0]),
            "last_month": str(dates[-1]),
            "samples": 564,
            "weighting": "equal monthly weights, not day weights",
        }
        return means, selected.latitude.values, selected.longitude.values, meta


def prepare(source, mdt, output, diagnostics, config_path):
    """Build one offline candidate; refuse existing final products/diagnostic folders."""
    output, diagnostics, source, mdt = map(Path, (output, diagnostics, source, mdt))
    manifest_path = output.with_suffix(".manifest.json")
    if output.exists() or manifest_path.exists() or diagnostics.exists():
        raise FileExistsError("Refuse to overwrite candidate or diagnostic outputs")
    output.parent.mkdir(parents=True, exist_ok=True)
    config_path = Path(config_path)
    with config_path.open("rb") as f:
        config = tomllib.load(f)
    if config["mixed_layer_depth"]["variant"] != "era5_bilinear":
        raise ValueError("Use selected primary bilinear H configuration")
    processed = Path(config["inputs"]["directory"])
    protected = [
        source,
        mdt,
        config_path,
        Path(config["surface_damping"]["configuration"]),
    ]
    protected += sorted(processed.glob("*.nc")) + sorted(processed.glob("*.json"))
    protected += sorted(p for p in partner_root().iterdir() if p.is_file())
    implementation = [Path(__file__), Path("src/ssta_model/analysis/circulation.py")]
    hashes = {str(p): fingerprint(p) for p in protected}
    manifest = {
        "source_fingerprints": hashes,
        "implementation_fingerprints": {str(p): fingerprint(p) for p in implementation},
        "revision": subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        ).stdout.strip(),
        "status": "offline candidate only; not selected or approved for runtime",
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "xarray": xr.__version__,
        },
        "constants": {
            "R_m": RADIUS,
            "Omega_s-1": OMEGA,
            "rho_kg_m3": RHO,
            "cp_J_kg_K": CP,
            "model_area_radius_m": 6371229.0,
            "g_m_s2": 9.81,
        },
        "interpolation": "earth-relative u/v separately; cyclic bilinear; all positive-weight source corners valid; no latitude extrapolation",
        "boundaries": "zero normal flux only at sampled ERA5 land; missing/inactive ocean and artificial domain edges unsupported",
        "closure": "stationary zero-subsurface-anomaly reservoir; lambda=max(-Su,0)/H; no damping for Su>=0",
    }
    with xr.open_dataset(processed / "era5_ocean_mask.nc") as original:
        ocean_ds = original.load()
    ocean = ocean_ds.ocean.values == 1
    lat, lon = ocean_ds.latitude.values, ocean_ds.longitude.values
    if not np.array_equal(ocean, ocean_ds.land_fraction.values < 0.5):
        raise ValueError("ERA5 ocean classification mismatch")
    h = np.full(ocean.shape, np.nan)
    active = np.zeros(ocean.shape, dtype=bool)
    for hemisphere in ["north", "south"]:
        products = load_hemisphere(processed, hemisphere, ocean_ds, "era5_bilinear")
        surface = products["surface"]
        _, mask = initial_temperature(surface, config["initial_conditions"], hemisphere)
        indices = np.rint((90 - surface.latitude.values) * 4).astype(int)
        h[indices] = surface.H.values
        active[indices] = mask
        run = Path(config["output"]["directory"]) / f"{hemisphere}_sst.nc"
        with xr.open_dataset(run) as d:
            if not (
                np.array_equal(d.longitude, lon)
                and np.array_equal(d.latitude, surface.latitude)
                and np.array_equal(d.input_valid.values == 1, mask)
                and np.array_equal(d.H.values, surface.H.values, equal_nan=True)
            ):
                raise ValueError(
                    "Selected H/domain differs from primary runtime output"
                )
        manifest.setdefault("primary_runtime_references", {})[hemisphere] = {
            "path": str(run),
            "H_array_sha256": hashlib.sha256(surface.H.values.tobytes()).hexdigest(),
            "active_array_sha256": hashlib.sha256(mask.tobytes()).hexdigest(),
        }
    (tx, ty), windlat, windlon, windmeta = wind_climatology(source)
    if not (np.array_equal(lat, windlat) and np.array_equal(lon, windlon)):
        raise ValueError("Wind/native grid differs")
    manifest["wind"] = windmeta
    mx, my, w = ekman_pumping(tx, ty, lat, lon, ocean=ocean)
    _, _, w_strict = ekman_pumping(
        tx, ty, lat, lon, ocean=ocean_ds.land_fraction.values < 0.05
    )
    with xr.open_dataset(mdt) as d:
        source_lat, source_lon = d.LAT.values, d.LON0_720.values
        eta = d.MDOT.values[0].astype(float) / 100
        if not (
            np.isclose(source_lon[-1] - source_lon[0], 360)
            and np.array_equal(eta[:, 0], eta[:, -1], equal_nan=True)
        ):
            raise ValueError("Expected equal duplicated MDT endpoints")
        source_lon = source_lon[:-1]
        eta = eta[:, :-1]
    u0, v0 = periodic_geostrophy(eta, source_lat, source_lon)
    u = strict_periodic_interpolation(u0, source_lat, source_lon, lat, lon)
    v = strict_periodic_interpolation(v0, source_lat, source_lon, lat, lon)
    u = np.where(ocean, u, np.nan)
    v = np.where(ocean, v, np.nan)
    uek = np.full(h.shape, np.nan)
    vek = uek.copy()
    hvalid = np.isfinite(h) & (h > 0)
    np.divide(mx, h, out=uek, where=hvalid & np.isfinite(mx))
    np.divide(my, h, out=vek, where=hvalid & np.isfinite(my))
    rows = np.flatnonzero((lat >= source_lat.min()) & (lat <= source_lat.max()))[::-1]
    sgeo = np.full(h.shape, np.nan)
    rate, fv_area, budget, faces = finite_volume_subduction(
        np.where(active, h, np.nan)[rows],
        u[rows],
        v[rows],
        lat[rows],
        lon,
        ocean[rows],
        return_faces=True,
    )
    model_areas = np.asarray(spherical_cell_areas(ocean_ds))
    areas = np.asarray(spherical_cell_areas(ocean_ds, radius_m=RADIUS))
    if not np.allclose(fv_area, areas[rows], rtol=1e-10, atol=0):
        raise ValueError("Circulation finite-volume areas differ from saved areas")
    labels, budgets = connected_budgets(rate, fv_area, faces)
    sgeo[rows] = rate
    su = subduction(sgeo, w)
    lam, timescale = obduction_damping(su, h)
    gamma = RHO * CP * h * lam
    gamma_config = tomllib.loads(
        Path(config["surface_damping"]["configuration"]).read_text()
    )
    manifest["surface_damping_configuration"] = gamma_config
    dims = ("latitude", "longitude")
    fields = {
        "tau_x": (
            tx,
            "N m-2",
            "1979–2025 equal-month eastward mean turbulent surface stress",
        ),
        "tau_y": (
            ty,
            "N m-2",
            "1979–2025 equal-month northward mean turbulent surface stress",
        ),
        "M_x": (mx, "m2 s-1", "Eastward Ekman transport, ocean centres only"),
        "M_y": (my, "m2 s-1", "Northward Ekman transport, ocean centres only"),
        "w_Ek": (
            w,
            "m s-1",
            "Upward-positive spherical Ekman pumping, ERA5 <0.5 ocean stencil",
        ),
        "w_Ek_strict": (
            w_strict,
            "m s-1",
            "Diagnostic pumping using partner <0.05 ocean stencil",
        ),
        "u_geo": (u, "m s-1", "Eastward Maximenko source-derived geostrophic velocity"),
        "v_geo": (
            v,
            "m s-1",
            "Northward Maximenko source-derived geostrophic velocity",
        ),
        "u_Ek": (
            uek,
            "m s-1",
            "Candidate mixed-layer mean Ekman velocity M_x/H, not integrated",
        ),
        "v_Ek": (
            vek,
            "m s-1",
            "Candidate mixed-layer mean Ekman velocity M_y/H, not integrated",
        ),
        "S_geo": (
            sgeo,
            "m s-1",
            "Downward-positive -div(H v_geo) from native-grid shared faces",
        ),
        "S_u": (
            su,
            "m s-1",
            "Downward-positive total S_geo - w_Ek, each contribution once",
        ),
        "lambda_obd": (lam, "s-1", "Candidate obduction-only damping max(-S_u,0)/H"),
        "gamma_obd": (gamma, "W m-2 K-1", "Diagnostic equivalent rho cp H lambda_obd"),
        "obduction_timescale_days": (
            timescale / 86400,
            "d",
            "1/lambda where positive; NaN at zero or missing damping",
        ),
        "obduction_timescale_years": (
            timescale / 31557600,
            "31557600 s",
            "Julian-year damping timescale; NaN at zero/missing damping",
        ),
        "H": (h, "m", "Unmodified selected bilinear de Boyer Montégut fixed H"),
        "cell_area": (
            areas,
            "m2",
            "Circulation sphere cell area with R=6371000 m, pole edges clipped",
        ),
        "model_cell_area": (
            model_areas,
            "m2",
            "Unchanged model area convention R=6371229 m, coverage reporting",
        ),
    }
    ds = xr.Dataset(
        {
            name: (dims, a, {"units": unit, "long_name": desc})
            for name, (a, unit, desc) in fields.items()
        },
        coords={"latitude": ocean_ds.latitude, "longitude": ocean_ds.longitude},
    )
    masks = {
        "ocean": ocean,
        "model_active": active,
        "valid_H": hvalid,
        "valid_geo_east": np.isfinite(u),
        "valid_geo_north": np.isfinite(v),
        "valid_geo_vector": np.isfinite(u) & np.isfinite(v),
        "valid_Ekman_transport": np.isfinite(mx) & np.isfinite(my),
        "valid_Ekman_velocity": np.isfinite(uek) & np.isfinite(vek),
        "valid_Ekman_pumping": np.isfinite(w),
        "valid_S_geo": np.isfinite(sgeo),
        "valid_S_u": np.isfinite(su),
        "circulation_valid": active & np.isfinite(su) & np.isfinite(lam),
    }
    for name, mask in masks.items():
        ds[name] = (
            dims,
            mask.astype("i1"),
            {
                "units": "1",
                "long_name": name.replace("_", " "),
                "flag_values": np.array([0, 1], dtype="i1"),
                "flag_meanings": "unavailable available",
            },
        )
    ds.attrs = {
        "Conventions": "CF-1.10",
        "title": "Offline candidate fixed mean circulation on native ERA5 grid",
        "status": manifest["status"],
        "wind_period": "1979-01/2025-12; 564 equal-weight months",
        "geostrophic_period": "Maximenko/Niiler declared 1992–2002 mean; local MDT sparse metadata",
        "H_framework": "selected fixed late-winter maximum monthly de Boyer Montégut (2023), no Holte",
        "closure": manifest["closure"],
        "manifest_file": manifest_path.name,
        "no_runtime_integration": "No solver, forcing, H, active domain or polar-cap treatment changes",
    }
    manifest["conservation"] = {
        "overall": budget,
        "regions": budgets,
        "region_count": len(budgets),
    }
    from ssta_model.analysis.mean_circulation import diagnose

    diagnostics.mkdir(parents=True)
    manifest["diagnostics"] = diagnose(ds, diagnostics, config)
    manifest["inputs_unchanged"] = all(
        fingerprint(Path(p)) == val for p, val in hashes.items()
    )
    if not manifest["inputs_unchanged"]:
        raise RuntimeError("Input fingerprint changed")
    # Exclusive final publication; another process cannot silently replace the path.
    with tempfile.NamedTemporaryFile(
        dir=output.parent, prefix=output.name + ".", suffix=".partial", delete=False
    ) as f:
        temporary = Path(f.name)
    try:
        ds.to_netcdf(
            temporary,
            encoding={
                k: {
                    "zlib": True,
                    "complevel": 4,
                    "dtype": ("i1" if k in masks else "f8"),
                }
                for k in ds.data_vars
            },
        )
        manifest["output_fingerprint"] = fingerprint(temporary)
        os.link(temporary, output)  # atomic publication; fails if destination exists
    finally:
        temporary.unlink()
    with tempfile.NamedTemporaryFile(
        mode="w",
        dir=manifest_path.parent,
        prefix=manifest_path.name + ".",
        suffix=".partial",
        delete=False,
    ) as f:
        manifest_temporary = Path(f.name)
        try:
            json.dump(
                manifest,
                f,
                indent=2,
                allow_nan=False,
                default=lambda a: a.item() if isinstance(a, np.generic) else a.tolist(),
            )
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            manifest_temporary.unlink()
            raise
    try:
        os.link(manifest_temporary, manifest_path)
    finally:
        manifest_temporary.unlink()
    print(f"Wrote offline candidate {output}", flush=True)
    return manifest
