"""Bounded February 1979 performance experiment, never a historical runner.

Input caches are prepared from validated native inputs by the profiling command.
Each invocation runs one month and writes only its endpoint and compact metrics.
"""

import json
import resource
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.configuration import load_configuration
from ssta_model.core.diffusion import DiffusionStepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import (
    aggregate,
    cache_identity,
    preview_inputs,
    projected_diffusion,
)
from ssta_model.physics.horizontal_diffusion import build_diffusion
from ssta_model.physics.masked_advection import MaskedMUSCL, WetFaces


def statistics(values, reference, area, valid):
    x, y, w = values[valid], reference[valid], area[valid]
    w = w / w.sum()
    mx, my = np.sum(w * x), np.sum(w * y)
    vx, vy = np.sum(w * (x - mx) ** 2), np.sum(w * (y - my) ** 2)
    return {
        "rmse_K": float(np.sqrt(np.sum(w * (x - y) ** 2))),
        "maximum_difference_K": float(np.max(abs(x - y))),
        "mean_K": float(mx),
        "reference_mean_K": float(my),
        "variance_K2": float(vx),
        "reference_variance_K2": float(vy),
        "correlation": float(np.sum(w * (x - mx) * (y - my)) / np.sqrt(vx * vy))
        if vx * vy > 0
        else None,
    }


def benchmark(root, factor=1, engine="numpy", days=0):
    root = Path(root)
    if factor not in (1, 2, 4) or engine not in ("numpy", "c") or days not in (0, 7):
        raise ValueError("Only reviewed one-month benchmark policies are supported")
    manifest = json.loads((root / "input_manifest.json").read_text())
    for kind in ["source_sha256", "cache_sha256"]:
        for filename, expected in manifest[kind].items():
            if checksum(Path(filename)) != expected:
                raise ValueError(
                    "Benchmark source/cache differs from recorded manifest"
                )
    destination = root / f"factor{factor}_{engine}_{days or 'monthly'}"
    if (destination / "metrics.json").exists():
        raise FileExistsError("Completed benchmark exists; choose a new root")
    destination.mkdir(exist_ok=True)
    config = load_configuration("configs/historical_surface_flux_bilinear_h.toml")
    kernel, compilation = (None, None)
    if engine == "c":
        kernel, compilation = load_kernel(root / "kernel_cache")
    result = {
        "factor": factor,
        "engine": engine,
        "maximum_coupling_days": days,
        "compilation": compilation,
        "hemispheres": {},
    }
    started_all = perf_counter()
    for hemisphere in ["north", "south"]:
        started = perf_counter()
        with np.load(root / f"{hemisphere}_inputs.npz") as archive:
            native = {k: archive[k] for k in archive.files}
        timing = {"input_cache_read": perf_counter() - started}
        started = perf_counter()
        data = preview_inputs(native, factor) if factor > 1 else native
        geometry = (
            projected_diffusion(native, data, 1000.0)
            if factor > 1
            else build_diffusion(
                data["latitude"],
                data["longitude"],
                data["area"],
                data["H"],
                data["active"],
                1000.0,
            )
        )
        diffusion = DiffusionStepper(
            geometry,
            data["H"],
            data["area"],
            1025,
            3990,
            16.072239642825945,
            **config["solver"],
        )
        grid = MaskedMUSCL(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=kernel,
            connectivity=WetFaces(native["ocean"], data.get("mapping")),
        )
        timing["input_preparation_geometry"] = perf_counter() - started
        started = perf_counter()
        forcing = np.einsum("k,kij->ij", data["pc"], data["beta"])
        timing["forcing"] = perf_counter() - started
        left, right = grid.native_left[grid.open], grid.native_right[grid.open]
        g0 = 0.5 * (data["initial"].ravel()[left] + data["initial"].ravel()[right])
        g1 = 0.5 * (data["following"].ravel()[left] + data["following"].ravel()[right])
        duration = 28 * 86400
        pieces = int(np.ceil(28 / days)) if days else 1
        dt = duration / pieces
        state = data["initial"].copy()
        control = state.copy()
        advection_diagnostics, diffusion_diagnostics = [], []
        timing.update(surface_diffusion=0.0, advection=0.0, matched_control=0.0)
        for piece in range(pieces):
            started = perf_counter()
            state, diagnostic = diffusion.step(state, forcing, dt)
            timing["surface_diffusion"] += perf_counter() - started
            diffusion_diagnostics.append(diagnostic)
            if pieces == 1:
                control = state.copy()
            else:
                started = perf_counter()
                control, _ = diffusion.step(control, forcing, dt)
                timing["matched_control"] += perf_counter() - started

            def boundary(seconds):
                fraction = (piece * dt + seconds) / duration
                return ((1 - fraction) * g0 + fraction * g1,)

            started = perf_counter()
            state, diagnostic = grid.step(state, dt, boundary)
            timing["advection"] += perf_counter() - started
            advection_diagnostics.append(diagnostic)
        with np.load(root / f"{hemisphere}_reference.npz") as archive:
            reference, reference_control = archive["sst"], archive["control"]
        if factor > 1:
            weights = native["area"] * native["H"]
            reference = aggregate(
                reference, weights, data["mapping"], state.shape, native["active"]
            )
            reference_control = aggregate(
                reference_control,
                weights,
                data["mapping"],
                state.shape,
                native["active"],
            )
        metrics = {}
        for label, mask in [
            ("active", data["active"]),
            ("core", data["core"]),
            ("boundary", data["active"] & ~data["core"]),
        ]:
            if mask.any():
                metrics[label] = statistics(state, reference, data["area"], mask)
                metrics[label + "_response"] = statistics(
                    state - control, reference - reference_control, data["area"], mask
                )
        started = perf_counter()
        output = xr.Dataset(
            {
                "sst_anomaly": (
                    ("time", "latitude", "longitude"),
                    state[None].astype("f4"),
                ),
                "initial_sst_anomaly": (
                    ("latitude", "longitude"),
                    data["initial"].astype("f4"),
                ),
                "control": (
                    ("time", "latitude", "longitude"),
                    control[None].astype("f4"),
                ),
                "H": (("latitude", "longitude"), data["H"]),
                "cell_area": (("latitude", "longitude"), data["area"]),
                "advection_core": (
                    ("latitude", "longitude"),
                    data["core"].astype("i1"),
                ),
            },
            coords={
                "time": [np.datetime64("1979-03-01", "ns")],
                "latitude": data["latitude"],
                "longitude": data["longitude"],
            },
            attrs={
                "forcing_month": "1979-02",
                "initial_month": "1979-01",
                "purpose": "One-month experimental performance benchmark, not production preview",
            },
        )
        output.sst_anomaly.attrs["units"] = "K"
        output.H.attrs["units"] = "m"
        output.cell_area.attrs["units"] = "m2"
        output.to_netcdf(destination / f"{hemisphere}.nc")
        timing["monthly_output"] = perf_counter() - started
        result["hemispheres"][hemisphere] = {
            "seconds": timing,
            "metrics": metrics,
            "active_cells": int(data["active"].sum()),
            "core_cells": int(data["core"].sum()),
            "active_area_m2": float(data["area"][data["active"]].sum()),
            "core_area_m2": float(data["area"][data["core"]].sum()),
            "native_core_area_m2": float(native["area"][native["core"]].sum()),
            "volume_m3": float(np.nansum(data["area"] * data["H"])),
            "initial_content_K_m3": float(
                np.nansum(data["area"] * data["H"] * data["initial"])
            ),
            "final_content_K_m3": float(np.nansum(data["area"] * data["H"] * state)),
            "advection": advection_diagnostics,
            "diffusion": diffusion_diagnostics,
            "output_bytes": (destination / f"{hemisphere}.nc").stat().st_size,
        }
        print(hemisphere, factor, engine, days, timing, flush=True)
    result["total_seconds"] = perf_counter() - started_all
    result["peak_rss_bytes_macos"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result["cache_specification"] = {
        "parameters": config["parameters"],
        "surface_damping": config["surface_damping"],
        "physics": config["physics"],
        "solver": config["solver"],
        "factor": factor,
        "engine": engine,
        "days": days,
        "month": "1979-02",
        "cfl": 0.25,
        "boundary": "original baseline monthly linear interpolation",
    }
    result["cache_specification"]["data"] = manifest
    result["cache_specification"]["code"] = {
        str(p): checksum(p)
        for folder in ["physics", "core", "data", "analysis"]
        for p in sorted((Path("src/ssta_model") / folder).glob("*"))
        if p.suffix in [".py", ".c"]
    }
    result["configuration_identity"] = cache_identity(result["cache_specification"])
    (destination / "metrics.json").write_text(json.dumps(result, indent=2))
    return result
