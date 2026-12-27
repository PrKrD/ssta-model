"""Prepare fixed February inputs and profile the NumPy reference, one month only."""

import cProfile
import json
import pstats
import resource
import time
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.core.configuration import load_configuration
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.data.model_inputs import extratropics, spherical_cell_areas
from ssta_model.data.prepare import checksum
from ssta_model.data.runtime import initial_temperature, load_hemisphere
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import (
    MaskedMUSCL,
    WetFaces,
    supported_geometry,
)


def write_manifest(root):
    """Bind prepared arrays to current scientific sources; never reuse blindly."""
    root = Path(root)
    sources = [
        Path("data/processed") / name
        for name in [
            "era5_ocean_mask.nc",
            "mean_circulation_era5_1979_2025.nc",
            *[
                f"{h}_{p}.nc"
                for h in ["north", "south"]
                for p in [
                    "pcs",
                    "regression",
                    "surface",
                    "surface_h_era5_bilinear",
                    "era5_ssta",
                ]
            ],
        ]
    ]
    sources.extend(
        Path("runs/historical_surface_flux_bilinear_h") / f"{h}_sst.nc"
        for h in ["north", "south"]
    )
    caches = [
        root / f"{h}_{p}.npz"
        for h in ["north", "south"]
        for p in ["inputs", "reference"]
    ]
    manifest = {
        "source_sha256": {str(p): checksum(p) for p in sources},
        "cache_sha256": {str(p): checksum(p) for p in caches},
        "month": "1979-02",
        "initial_month": "1979-01",
    }
    (root / "input_manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest


def prepare_profile(root="runs/sst_performance_study"):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    if (root / "north_reference.npz").exists():
        raise FileExistsError("Use a new output directory; preserve measured reference")
    config = load_configuration("configs/historical_surface_flux_bilinear_h.toml")
    results = {}
    profile = cProfile.Profile()
    profile.enable()
    with xr.open_dataset("data/processed/era5_ocean_mask.nc") as ds:
        ocean = ds.load()
    areas = spherical_cell_areas(ocean)
    for hemi in ["north", "south"]:
        times = {}
        start = time.perf_counter()
        products = load_hemisphere(Path("data/processed"), hemi, ocean, "era5_bilinear")
        surface = products["surface"]
        initial, valid = initial_temperature(
            surface, config["initial_conditions"], hemi
        )
        area = extratropics(areas, hemi).values
        with xr.open_dataset("data/processed/mean_circulation_era5_1979_2025.nc") as ds:
            d = (
                ds[["H", "model_active", "u_geo", "v_geo", "u_Ek", "v_Ek"]]
                .sel(latitude=surface.latitude)
                .load()
            )
        assert np.array_equal(d.H, surface.H, equal_nan=True) and np.array_equal(
            d.model_active.values == 1, valid
        )
        with xr.open_dataset(
            f"runs/historical_surface_flux_bilinear_h/{hemi}_sst.nc"
        ) as ds:
            assert str(ds.forcing_month.values[0]) == "1979-02"
            following = ds.sst_anomaly.isel(time=0).values.astype(float)
        times["input_loading_validation"] = time.perf_counter() - start
        lat = surface.latitude.values
        lon = surface.longitude.values
        h = surface.H.values
        wet = extratropics(ocean, hemi).ocean.values == 1
        start = time.perf_counter()
        geom = supported_geometry(
            lat,
            area,
            h,
            d.u_geo.values + d.u_Ek.values,
            d.v_geo.values + d.v_Ek.values,
            wet,
            valid,
        )
        grid = MaskedMUSCL(
            area * h,
            geom["core"],
            geom["east"],
            geom["south"],
            connectivity=WetFaces(wet),
        )
        dg = build_diffusion(lat, lon, area, h, valid, 1000.0)
        diff = DiffusionStepper(
            dg, h, area, 1025, 3990, 16.072239642825945, **config["solver"]
        )
        times["geometry_setup"] = time.perf_counter() - start
        start = time.perf_counter()
        forcing = reconstruct_month(
            products["pcs"].standardized_pc.values[1],
            products["regression"].coefficient.values,
        )
        times["forcing"] = time.perf_counter() - start
        start = time.perf_counter()
        state, di = diff.step(initial, forcing, 28 * 86400)
        times["surface_diffusion"] = time.perf_counter() - start
        nl, nr = grid.native_left[grid.open], grid.native_right[grid.open]
        g0 = 0.5 * (initial.ravel()[nl] + initial.ravel()[nr])
        g1 = 0.5 * (following.ravel()[nl] + following.ravel()[nr])

        def boundary(s):
            f = s / (28 * 86400)
            return ((1 - f) * g0 + f * g1,)

        start = time.perf_counter()
        new, ad = grid.step(state, 28 * 86400, boundary)
        times["advection"] = time.perf_counter() - start
        np.savez_compressed(
            root / f"{hemi}_inputs.npz",
            latitude=lat,
            longitude=lon,
            area=area,
            H=h,
            active=valid,
            ocean=wet,
            initial=initial,
            following=following,
            forcing=forcing,
            beta=products["regression"].coefficient.values,
            pc=products["pcs"].standardized_pc.values[1],
            core=geom["core"],
            east=geom["east"],
            south=geom["south"],
        )
        np.savez_compressed(root / f"{hemi}_reference.npz", sst=new, control=state)
        results[hemi] = {
            "timing": times,
            "diagnostics": ad,
            "diffusion": di,
            "active_cells": int(valid.sum()),
            "core_cells": int(geom["core"].sum()),
        }
        print(hemi, times, flush=True)
    profile.disable()
    profile.dump_stats(root / "original.prof")
    with (root / "original_profile.txt").open("w") as stream:
        pstats.Stats(profile, stream=stream).strip_dirs().sort_stats(
            "cumulative"
        ).print_stats(45)
    results["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (root / "original.json").write_text(json.dumps(results, indent=2))
    write_manifest(root)
