"""Source-bound fixed half-degree inputs and explicit wet-footprint display weights."""

import json
import tempfile
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr
from scipy.sparse import coo_matrix, load_npz, save_npz

from ssta_model.core.configuration import load_configuration
from ssta_model.paths import cache_root, resolve_path, source_key
from ssta_model.physics.horizontal_diffusion import DiffusionGeometry
from ssta_model.physics.masked_advection import WetFaces, supported_geometry

from .model_inputs import extratropics, spherical_cell_areas
from .prepare import checksum
from .preview import cache_identity, preview_inputs, projected_diffusion
from .runtime import initial_temperature, load_hemisphere


def footprint_weights(latitude, longitude, area, active, mapping, keys):
    """Uniform wet fraction within each native footprint; exact spherical overlaps.

    No extrapolation across land: each native active wet footprint contributes
    only its own area. Parent footprints beyond ±20 are clipped to viewer bounds.
    Longitude overlap is cyclic, including the split footprint at the dateline.
    """
    indices = np.flatnonzero(active)
    y, x = np.unravel_index(indices, active.shape)
    lat = latitude[y]
    lon = (longitude[x] + 180) % 360 - 180
    south, north = np.maximum(lat - 0.125, -90), np.minimum(lat + 0.125, 90)
    west = lon - 0.125
    denominator = np.sin(np.deg2rad(north)) - np.sin(np.deg2rad(south))
    lookup = np.full(259200, -1, int)
    lookup[keys] = np.arange(len(keys))
    rows, columns, values = [], [], []
    for dy in [0, 1]:
        row = np.floor((south + 90) * 2).astype(int) + dy
        overlap = np.maximum(
            0.0,
            np.sin(np.deg2rad(np.minimum(north, -90 + (row + 1) / 2)))
            - np.sin(np.deg2rad(np.maximum(south, -90 + row / 2))),
        )
        for dx in [0, 1]:
            col = np.floor((west + 180) * 2).astype(int) + dx
            width = np.maximum(
                0.0,
                np.minimum(west + 0.25, -180 + (col + 1) / 2)
                - np.maximum(west, -180 + col / 2),
            )
            target = lookup[np.clip(row, 0, 359) * 720 + col % 720]
            weight = area.ravel()[indices] * overlap / denominator * width / 0.25
            use = (target >= 0) & (weight > 0) & (row >= 0) & (row < 360)
            rows.append(target[use])
            columns.append(mapping.ravel()[indices[use]])
            values.append(weight[use])
    return coo_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
        shape=(len(keys), int(mapping.max()) + 1),
    ).tocsr()


def sources(root, config=None):
    """List standard paths without reading files; builds pass the resolved configuration."""
    paths = [
        resolve_path(root, "data/processed") / name
        for name in [
            "era5_ocean_mask.nc",
            "mean_circulation_era5_1979_2025.nc",
            *[
                f"{h}_{kind}.nc"
                for h in ["north", "south"]
                for kind in [
                    "pcs",
                    "regression",
                    "surface",
                    "surface_h_era5_bilinear",
                    "era5_ssta",
                ]
            ],
        ]
    ]
    paths += [
        root / "frontend/public/data/static" / name
        for name in ["manifest.json", "depth.bin"]
    ]
    paths += [
        root / "src/ssta_model" / name
        for name in [
            "data/preview.py",
            "data/preview_cache.py",
            "physics/masked_advection.py",
            "physics/horizontal_diffusion.py",
            "data/runtime.py",
            "data/model_inputs.py",
            "core/configuration.py",
            "physics/advection.py",
            "paths.py",
            "data/prepare.py",
        ]
    ]
    return paths + [
        root / "configs/historical_surface_flux_bilinear_h.toml",
        Path(config["surface_damping"]["configuration"])
        if config is not None
        else root / "configs/surface_damping.toml",
    ]


def prepare_cache(root):
    root = Path(root).resolve()
    started = perf_counter()
    base = cache_root(root) / "preview"
    base.mkdir(parents=True, exist_ok=True)
    config = load_configuration(
        root / "configs/historical_surface_flux_bilinear_h.toml", root
    )
    initial = config["initial_conditions"]
    if initial.get("kind") != "era5" or initial["month"] != "1979-01":
        raise ValueError("Preview requires January 1979 ERA5 initial conditions")
    paths = sources(root, config)
    fingerprints = {source_key(root, p): checksum(p) for p in paths}
    identity = cache_identity(
        {
            "schema": "half-degree-wet-footprints-v3",
            "libraries": {
                k: version(k) for k in ("numpy", "scipy", "xarray", "netCDF4")
            },
            "sources": fingerprints,
        }
    )
    folder = base / identity
    if folder.exists():
        # Rebuilding identical Static assets changes mtimes, not scientific identity.
        # Recheck hashes before reuse; never overwrite a damaged cache in place.
        manifest = json.loads((folder / "manifest.json").read_text())
        expected = {
            "north.npz",
            "south.npz",
            "north_overlap.npz",
            "south_overlap.npz",
            "era5.npy",
            "display_area.npy",
        }
        if (
            manifest.get("identity") == identity
            and set(manifest["products"]) == expected
            and {p.name for p in folder.iterdir()} == expected | {"manifest.json"}
            and manifest.get("sources") == fingerprints
            and all(
                checksum(folder / name) == digest
                for name, digest in manifest["products"].items()
            )
        ):
            return (
                folder,
                manifest,
                {"seconds": perf_counter() - started, "reused": True},
            )
        raise ValueError(
            "Static cache integrity failed; preserve damaged products for review"
        )
    target = folder
    folder = Path(tempfile.mkdtemp(prefix=".building-", dir=base))
    historical = json.loads(
        (root / "frontend/public/data/static/manifest.json").read_text()
    )
    keys = np.array(
        [int(c["id"].removeprefix("comparison-")) for c in historical["grid"]["cells"]]
    )
    era = np.zeros((24, len(keys)), dtype="f8")
    display_area = np.zeros(len(keys))
    with xr.open_dataset(resolve_path(root, "data/processed/era5_ocean_mask.nc")) as ds:
        ocean = ds.load()
    areas = spherical_cell_areas(ocean)
    for hemisphere in ["north", "south"]:
        products = load_hemisphere(
            resolve_path(root, "data/processed"), hemisphere, ocean, "era5_bilinear"
        )
        surface = products["surface"]
        initial, active = initial_temperature(
            surface,
            {
                **config["initial_conditions"],
                "directory": str(resolve_path(root, "data/processed")),
            },
            hemisphere,
        )
        area = extratropics(areas, hemisphere).values
        with xr.open_dataset(
            resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
        ) as original:
            circulation = original.sel(latitude=surface.latitude).load()
        if not np.array_equal(
            circulation.H, surface.H, equal_nan=True
        ) or not np.array_equal(circulation.model_active.values == 1, active):
            raise ValueError("Circulation/H/domain mismatch")
        raw = extratropics(ocean, hemisphere).ocean.values
        if not np.isin(raw, [0, 1]).all():
            raise ValueError("Unknown native wet footprint")
        wet = raw == 1
        native = dict(
            latitude=surface.latitude.values,
            longitude=surface.longitude.values,
            area=area,
            H=surface.H.values,
            active=active,
            ocean=wet,
            initial=initial,
            following=initial,
            beta=products["regression"].coefficient.values,
            pc=products["pcs"].standardized_pc.values[1],
        )
        native.update(
            supported_geometry(
                native["latitude"],
                area,
                native["H"],
                circulation.u_geo.values + circulation.u_Ek.values,
                circulation.v_geo.values + circulation.v_Ek.values,
                wet,
                active,
            )
        )
        coarse = preview_inputs(native, 2)
        geometry = projected_diffusion(native, coarse, 1.0)
        coarse["pcs"] = products["pcs"].standardized_pc.values[:24]
        coarse["native_mapping"] = coarse.pop("mapping")
        for name in [
            "active",
            "mapping",
            "mass",
            "area",
            "left",
            "right",
            "conductance",
        ]:
            coarse["diffusion_" + name] = getattr(geometry, name)
        # No full native input cube is retained in the static cache.
        np.savez(folder / f"{hemisphere}.npz", native_ocean=wet, **coarse)
        weights = footprint_weights(
            native["latitude"],
            native["longitude"],
            area,
            active,
            coarse["native_mapping"],
            keys,
        )
        save_npz(folder / f"{hemisphere}_overlap.npz", weights)
        native_weights = footprint_weights(
            native["latitude"],
            native["longitude"],
            area,
            active,
            np.arange(active.size).reshape(active.shape),
            keys,
        )
        denominator = np.asarray(native_weights.sum(axis=1)).ravel()
        display_area += denominator
        with xr.open_dataset(
            resolve_path(root, f"data/processed/{hemisphere}_era5_ssta.nc")
        ) as observations:
            for i in range(24):
                if str(observations.time.values[i].astype("datetime64[M]")) != str(
                    np.datetime64("1979-01", "M") + i
                ):
                    raise ValueError("ERA5 calendar mismatch")
                values = observations.sst_anomaly.isel(time=i).values
                if not np.isfinite(values[active]).all():
                    raise ValueError("ERA5 missing on preview comparison support")
                era[i] += native_weights @ np.where(active, values, 0).ravel()
    np.divide(era, display_area, out=era, where=display_area > 0)
    era[:, display_area == 0] = np.nan
    np.save(folder / "era5.npy", era.astype("f4"))
    np.save(folder / "display_area.npy", display_area)
    manifest = {
        "identity": identity,
        "sources": fingerprints,
        "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
        "description": "Exact native active wet-footprint spherical overlap; uniform subcell wet fraction; clipped to existing extratropical display geometry",
    }
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2))
    if fingerprints != {source_key(root, p): checksum(p) for p in paths}:
        raise ValueError("Changed preview dependencies during preparation")
    folder.rename(target)
    return target, manifest, {"seconds": perf_counter() - started, "reused": False}


def load_cached(folder, hemisphere):
    with np.load(folder / f"{hemisphere}.npz") as archive:
        data = {name: archive[name] for name in archive.files}
    if "native_ocean" in data:
        data["connectivity"] = WetFaces(
            data.pop("native_ocean"), data["native_mapping"]
        )
    left, right, conductance = (
        data["diffusion_" + k] for k in ["left", "right", "conductance"]
    )
    n = len(data["diffusion_mass"])
    matrix = coo_matrix(
        (
            np.r_[conductance, conductance, -conductance, -conductance],
            (np.r_[left, right, left, right], np.r_[left, right, right, left]),
        ),
        shape=(n, n),
    ).tocsr()
    active, mapping = data["diffusion_active"], data["diffusion_mapping"]
    _, first = np.unique(mapping, return_index=True)
    rows = active[first] // data["active"].shape[1]
    entries = matrix.tocoo()
    keep = rows[entries.row] == rows[entries.col]
    line = coo_matrix(
        (entries.data[keep], (entries.row[keep], entries.col[keep])), shape=matrix.shape
    ).tocsr()
    geometry = DiffusionGeometry(
        data["active"].shape,
        active,
        mapping,
        data["diffusion_mass"],
        data["diffusion_area"],
        matrix,
        line,
        left,
        right,
        conductance,
    )
    return data, geometry, load_npz(folder / f"{hemisphere}_overlap.npz")
