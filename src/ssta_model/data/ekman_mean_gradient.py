"""Source-bound optional native Ekman heating maps and area-consistent preview.

The background is a provisional ERA5 surface-temperature proxy, never an
observed fixed-layer depth average. Scientific source files are read-only.
"""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.preview_cache import load_cached
from ssta_model.data.wind_stress import EXTERNAL, validate_fit
from ssta_model.paths import cache_root, resolve_path, source_key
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


def coarse_heating(coefficient, area, active, mapping, shape):
    """Conserve supported native integrated heating; never inflate partial tiles."""
    coefficient = np.asarray(coefficient)
    support = active & np.isfinite(coefficient).all(axis=0)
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
    root = Path(root)
    external = resolve_path(root, EXTERNAL)
    provenance = json.loads((external / "manifest.json").read_text())
    paths = [
        resolve_path(root, f"data/processed/{h}_era5_ssta.nc")
        for h in ["north", "south"]
    ]
    paths += [
        external / f"{h}_{c}.nc"
        for h in ["north", "south"]
        for c in ["eastward", "northward"]
    ]
    hashes = {source_key(root, p): checksum(p) for p in paths}
    for p in paths[2:]:
        if hashes[source_key(root, p)] != provenance["sources"][p.name]["sha256"]:
            raise ValueError("Imported stress source identity changed")
    identity = cache_identity(
        {
            "schema": "ekman-mean-gradient-v1",
            "base": base_identity,
            "sources": hashes,
            "code": {
                name: checksum(root / "src/ssta_model" / name)
                for name in [
                    "physics/ekman_mean_gradient.py",
                    "data/ekman_mean_gradient.py",
                    "analysis/circulation.py",
                ]
            },
        }
    )
    folder = cache_root(root) / "ekman_mean_gradient" / identity
    if (folder / "manifest.json").exists():
        manifest = json.loads((folder / "manifest.json").read_text())
        if not all(
            checksum(folder / p) == sha for p, sha in manifest["products"].items()
        ):
            raise ValueError("Ekman mean-gradient cache integrity failed")
        return folder, manifest
    folder.mkdir(parents=True, exist_ok=False)
    report = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as circulation:
        for h in ["north", "south"]:
            data, _, _ = load_cached(base_cache, h)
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
            ocean, active = mean.ocean.values == 1, mean.model_active.values == 1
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
                coefficient, area, active, data["native_mapping"], data["active"].shape
            )
            np.savez(folder / f"{h}.npz", coefficient=coarse, support_fraction=fraction)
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
                attrs={"background_definition": BACKGROUND, "coarse_policy": POLICY},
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
        "identity": identity,
        "sources": hashes,
        "base_identity": base_identity,
        "background_definition": BACKGROUND,
        "coarse_policy": POLICY,
        "hemispheres": report,
        "units": "W m-2 per original standardized PC unit; positive warming",
        "transport": "slope-only Mx'=tau_y'/(rho f), My'=-tau_x'/(rho f); no mean, intercept or climatological stress",
        "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return folder, manifest


def load_heating(folder, hemisphere):
    with np.load(Path(folder) / f"{hemisphere}.npz") as archive:
        return {name: archive[name] for name in archive.files}
