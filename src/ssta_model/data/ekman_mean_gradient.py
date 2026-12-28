"""Source-bound optional native Ekman heating maps and area-consistent preview.

The background is a provisional ERA5 surface-temperature proxy, never an
observed fixed-layer depth average. Scientific source files are read-only.
"""

import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.artifact_retirement import bounded_path
from ssta_model.data.original_sources import required_data_file
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.wind_stress import EXTERNAL, validate_fit
from ssta_model.paths import resolve_path, source_key
from ssta_model.physics.ekman_mean_gradient import spherical_gradient, transport_heating

BACKGROUND = (
    "Provisional ERA5 surface-temperature proxy for fixed-layer mean temperature: "
    "equal mean of all 12 calendar-month sst_climatology fields, 1979–2025; "
    "not a measured depth-average"
)
POLICY = (
    "Sum supported native Q times active-ocean area, divide by entire coarse active "
    "area; preserve support fraction and missing unsupported coefficients. Solver "
    "omits unavailable contribution only; omission is not measured zero heating."
)


def coarse_heating(coefficient, area, active, mapping, shape, *, required):
    """Conserve supported native integrated heating; never inflate partial tiles."""
    coefficient = np.asarray(coefficient)
    if (
        required.dtype != bool
        or required.shape != active.shape
        or np.any(required & ~active)
        or not np.isfinite(coefficient[:, required]).all()
    ):
        raise ValueError("Missing required native Ekman heating")
    if (
        mapping.shape != active.shape
        or active.dtype != bool
        or mapping.dtype.kind not in "iu"
        or coefficient.shape[1:] != active.shape
        or np.any(mapping[active] < 0)
        or np.any(mapping[active] >= np.prod(shape))
        or not np.all(np.isfinite(area[active]) & (area[active] > 0))
    ):
        raise ValueError("Invalid native Ekman geometry")
    support = required
    size = int(np.prod(shape))
    total = np.bincount(mapping[active], weights=area[active], minlength=size)
    supported = np.bincount(mapping[support], weights=area[support], minlength=size)
    fraction = np.full(size, np.nan)
    np.divide(supported, total, out=fraction, where=total > 0)
    fields = []
    for c in coefficient:
        heat = np.bincount(
            mapping[support], weights=(area * c)[support], minlength=size
        )
        q = np.full(size, np.nan)
        np.divide(heat, total, out=q, where=supported > 0)
        fields.append(q.reshape(shape))
    return np.stack(fields), fraction.reshape(shape), support


def prepare_heating(root, base_cache, base_identity):
    root = Path(root).resolve()
    paths = [
        required_data_file(root, f"data/processed/{h}_era5_ssta.nc")
        for h in ("north", "south")
    ]
    paths += [
        required_data_file(root, f"{EXTERNAL}/{h}_{c}.nc")
        for h in ("north", "south")
        for c in ("eastward", "northward")
    ]
    paths += [
        required_data_file(root, EXTERNAL + "/manifest.json"),
        required_data_file(root, "data/processed/mean_circulation_era5_1979_2025.nc"),
    ]
    external = paths[6].parent
    provenance = json.loads(paths[6].read_text())
    base_cache = bounded_path(
        root, Path(base_cache).absolute().relative_to(root).as_posix()
    )
    base_files = {h: Path(base_cache) / f"{h}.npz" for h in ("north", "south")}
    base_manifest = json.loads(bounded_path(base_cache, "manifest.json").read_text())
    if base_manifest["identity"] != base_identity or any(
        p.is_symlink()
        or not p.is_file()
        or checksum(p) != base_manifest["products"][p.name]
        for p in base_files.values()
    ):
        raise ValueError("Ekman base geometry identity mismatch")
    hashes = {source_key(root, p): checksum(p) for p in paths}
    for p in paths[2:6]:
        if hashes[source_key(root, p)] != provenance["sources"][p.name]["sha256"]:
            raise ValueError("Imported stress source identity changed")
    spec = {
        "schema": "ekman-mean-gradient-v2",
        "geometry": {h: checksum(p) for h, p in base_files.items()},
        "base": base_identity,
        "sources": hashes,
        "code": {
            name: checksum(root / "src/ssta_model" / name)
            for name in [
                "physics/ekman_mean_gradient.py",
                "data/ekman_mean_gradient.py",
                "analysis/circulation.py",
                "data/wind_stress.py",
                "data/preview.py",
            ]
        },
    }
    identity = cache_identity(spec)
    folder = bounded_path(
        root, "runs/application_cache/ekman_mean_gradient/" + identity
    )
    grids = {}
    for h, p in base_files.items():
        with (
            np.load(p) as data,
            xr.open_dataset(
                resolve_path(root, f"data/processed/{h}_era5_ssta.nc")
            ) as obs,
        ):
            grids[h] = (
                data["native_mapping"],
                data["active"],
                obs.latitude.values,
                obs.longitude.values,
            )
    if folder.exists():
        return folder, _verify(folder, spec, grids)
    if shutil.disk_usage(root).free < sum(
        lat.size * lon.size * (15 * 8 + 1) + active.size * 13 * 8
        for _, active, lat, lon in grids.values()
    ):
        raise OSError("Insufficient storage for uncompressed Ekman products")
    folder.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder.parent, prefix=".ekman-") as tmp:
        stage = Path(tmp) / identity
        stage.mkdir()
        _build(root, external, stage, spec, grids)
        manifest = _verify(stage, spec, grids)
        if folder.exists() or folder.is_symlink():
            raise FileExistsError(folder)
        stage.rename(folder)
    return folder, manifest


def _build(root, external, folder, spec, grids):
    report = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as circulation:
        for h in ["north", "south"]:
            mapping, coarse_active, _, _ = grids[h]
            with xr.open_dataset(
                resolve_path(root, f"data/processed/{h}_era5_ssta.nc")
            ) as observations:
                climatology = observations.sst_climatology
                meta = json.loads(observations.attrs["provenance_json"])
                if (
                    climatology.dims != ("month", "latitude", "longitude")
                    or climatology.attrs.get("units") != "K"
                    or meta["climatology_years"] != [1979, 2025]
                    or not np.array_equal(observations.month, np.arange(1, 13))
                ):
                    raise ValueError(
                        "Expected twelve 1979–2025 ERA5 monthly SST climatologies in K"
                    )
                lat, lon = observations.latitude.values, observations.longitude.values
                # np.mean deliberately requires all twelve months, without skipna.
                background = np.mean(climatology.values, axis=0)
            mean = circulation.sel(latitude=lat)
            if not np.array_equal(lon, mean.longitude):
                raise ValueError("Temperature and circulation longitude differ")
            if (
                any(
                    mean[k].dims != ("latitude", "longitude")
                    for k in ("ocean", "model_active", "model_cell_area")
                )
                or not np.isin(mean.model_active, [0, 1]).all()
                or not np.isin(mean.ocean, [0, 1]).all()
            ):
                raise ValueError("Invalid native Ekman grid")
            ocean, active = mean.ocean.values == 1, mean.model_active.values == 1
            if np.any(active & ~ocean):
                raise ValueError("Active Ekman cells must be wet")
            area = mean.model_cell_area.values
            gx, gy = spherical_gradient(background, lat, lon, ocean)
            stress = []
            for c in ["eastward", "northward"]:
                with xr.open_dataset(external / f"{h}_{c}.nc") as original:
                    validate_fit(
                        original, h, c, circulation.latitude, circulation.longitude
                    )
                    stress.append(original.coefficient.sel(latitude=lat).values)
            coefficient = []
            for tx, ty in zip(*stress):
                mx, my, _ = ekman_pumping(tx, ty, lat, lon, ocean=ocean)
                coefficient.append(transport_heating(mx, my, gx, gy))
            coefficient = np.stack(coefficient)
            coarse, fraction, supported = coarse_heating(
                coefficient,
                area,
                active,
                mapping,
                coarse_active.shape,
                required=active
                & np.isfinite(gx)
                & np.isfinite(gy)
                & (abs(lat[:, None]) >= 10)
                & (abs(lat[:, None]) <= 85),
            )
            np.savez(
                folder / f"{h}.npz",
                coefficient=coarse,
                support_fraction=fraction,
                hemisphere=h,
                mode=np.arange(1, 13),
            )
            native = xr.Dataset(
                {
                    "background_temperature": (
                        ("latitude", "longitude"),
                        np.where(ocean, background, np.nan),
                    ),
                    "gradient_east": (("latitude", "longitude"), gx),
                    "gradient_north": (("latitude", "longitude"), gy),
                    "supported": (("latitude", "longitude"), supported.astype("i1")),
                    "coefficient": (
                        ("mode", "latitude", "longitude"),
                        np.where(supported[None], coefficient, np.nan),
                    ),
                },
                coords={"latitude": lat, "longitude": lon, "mode": np.arange(1, 13)},
                attrs={
                    "hemisphere": h,
                    "background_definition": BACKGROUND,
                    "coarse_policy": POLICY,
                },
            )
            for name in ["gradient_east", "gradient_north"]:
                native[name].attrs["units"] = "K m-1"
            native.background_temperature.attrs["units"] = "K"
            native.coefficient.attrs["units"] = (
                "W m-2 per original standardized PC unit"
            )
            native.to_netcdf(
                folder / f"{h}_native.nc",
                encoding={k: {"zlib": True, "complevel": 1} for k in native.data_vars},
            )
            report[h] = {
                "native_active_cells": int(active.sum()),
                "native_supported_cells": int(supported.sum()),
                "active_area_m2": float(area[active].sum()),
                "supported_area_m2": float(area[supported].sum()),
                "coarse_supported_cells": int(np.isfinite(coarse).all(0).sum()),
                "coarse_partial_cells": int(
                    ((fraction > 0) & (fraction < 1 - 1e-12)).sum()
                ),
                "gradient_policy": "Centred five-wet-point stencil; cyclic longitude, no one-sided edges, no exact poles; transport retains existing 10–85 degree support",
            }
    manifest = {
        "identity": cache_identity(spec),
        "spec": spec,
        "complete": True,
        "sources": spec["sources"],
        "base_identity": spec["base"],
        "background_definition": BACKGROUND,
        "coarse_policy": POLICY,
        "hemispheres": report,
        "units": "W m-2 per original standardized PC unit; positive warming",
        "transport": "slope-only Mx'=tau_y'/(rho f), My'=-tau_x'/(rho f); no mean, intercept or climatological stress",
        "products": {
            name: [checksum(folder / name), (folder / name).stat().st_size]
            for name in sorted(PRODUCTS)
        },
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2))


PRODUCTS = {h + suffix for h in ("north", "south") for suffix in (".npz", "_native.nc")}


def _verify(folder, spec, grids):
    def fail():
        raise ValueError(f"Ekman cache integrity failed: {folder.name}")

    if (
        folder.is_symlink()
        or not folder.is_dir()
        or {p.name for p in folder.iterdir()} != PRODUCTS | {"manifest.json"}
        or any(p.is_symlink() or not p.is_file() for p in folder.iterdir())
    ):
        fail()
    m = json.loads((folder / "manifest.json").read_text())
    if (
        m.get("complete") is not True
        or m.get("identity") != cache_identity(spec)
        or folder.name != m["identity"]
        or m.get("spec") != spec
        or m.get("sources") != spec["sources"]
        or m.get("base_identity") != spec["base"]
        or set(m.get("products", {})) != PRODUCTS
        or m.get("background_definition") != BACKGROUND
        or m.get("coarse_policy") != POLICY
        or set(m.get("hemispheres", {})) != {"north", "south"}
        or m.get("units") != "W m-2 per original standardized PC unit; positive warming"
    ):
        fail()
    for name in sorted(PRODUCTS):
        p = folder / name
        if [checksum(p), p.stat().st_size] != m["products"][name]:
            fail()
    for h, (mapping, active, lat, lon) in grids.items():
        a = load_heating(folder, h, m)
        f = a["support_fraction"]
        if (
            f.shape != active.shape
            or a["coefficient"].shape != (12, *active.shape)
            or not np.array_equal(np.isfinite(f), active)
            or np.isinf(f).any()
            or np.isinf(a["coefficient"]).any()
            or np.any((f[active] < 0) | (f[active] > 1))
            or not (np.isfinite(a["coefficient"]) == (f > 0)).all()
        ):
            fail()
        with xr.open_dataset(folder / f"{h}_native.nc") as d:
            if (
                d.attrs.get("hemisphere") != h
                or d.attrs.get("background_definition") != BACKGROUND
                or d.attrs.get("coarse_policy") != POLICY
                or set(d.data_vars)
                != {
                    "gradient_east",
                    "gradient_north",
                    "background_temperature",
                    "coefficient",
                    "supported",
                }
                or any(
                    d[k].dims != ("latitude", "longitude")
                    or d[k].attrs.get("units") != unit
                    for k, unit in (
                        ("gradient_east", "K m-1"),
                        ("gradient_north", "K m-1"),
                        ("background_temperature", "K"),
                    )
                )
                or int(d.supported.sum())
                != m["hemispheres"][h]["native_supported_cells"]
                or np.isinf(d.coefficient.values).any()
                or d.coefficient.dims != ("mode", "latitude", "longitude")
                or d.coefficient.attrs.get("units")
                != "W m-2 per original standardized PC unit"
                or not np.array_equal(d.mode, np.arange(1, 13))
                or not np.array_equal(d.latitude, lat)
                or not np.array_equal(d.longitude, lon)
                or d.supported.dims != ("latitude", "longitude")
                or d.supported.shape != mapping.shape
                or not np.isin(d.supported, [0, 1]).all()
                or not (np.isfinite(d.coefficient.values) == d.supported.values).all()
            ):
                fail()
    return m


def load_heating(folder, hemisphere, manifest):
    if hemisphere not in ("north", "south"):
        raise ValueError("Unknown heating hemisphere")
    path = Path(folder) / f"{hemisphere}.npz"
    if (
        Path(folder).is_symlink()
        or manifest.get("complete") is not True
        or manifest["spec"]["schema"] != "ekman-mean-gradient-v2"
        or set(manifest["products"]) != PRODUCTS
        or Path(folder).name != manifest["identity"]
        or manifest["identity"] != cache_identity(manifest["spec"])
        or path.is_symlink()
        or not path.is_file()
        or [checksum(path), path.stat().st_size] != manifest["products"][path.name]
    ):
        raise ValueError("Changed heating product")
    with np.load(path) as a:
        if (
            set(a.files) != {"hemisphere", "mode", "coefficient", "support_fraction"}
            or a["hemisphere"].item() != hemisphere
            or not np.array_equal(a["mode"], np.arange(1, 13))
        ):
            raise ValueError("Invalid heating product labels")
        return {name: a[name] for name in ("coefficient", "support_fraction")}
