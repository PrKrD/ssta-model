"""Fixed two-year interactive preview, using the existing scientific operators."""

import json
import math
import os
import resource
import shutil
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.interactive import DEFAULT_GAMMA, validate_gamma
from ssta_model.interactive_storage import completed_runs
from ssta_model.physics.masked_advection import MaskedMUSCL


def parameters(gamma=DEFAULT_GAMMA, kappa=1000.0, advection=True):
    gamma = validate_gamma(gamma)
    if (
        type(kappa) not in (int, float)
        or not math.isfinite(kappa)
        or not 0 <= kappa <= 5000
    ):
        raise ValueError("Diffusivity must be a finite number from 0 to 5000 m2/s")
    if type(advection) is not bool:
        raise ValueError("Advection must be boolean")
    return {
        "mode": "preview",
        "gamma_w_m2_k": gamma,
        "kappa_m2_s": float(kappa),
        "advection": advection,
        "resolution_degrees": 0.5,
        "start_month": "1979-01",
        "end_month": "1980-12",
        "max_coupling_days": 7,
        "cfl": 0.25,
        "split_order": "surface_then_advection",
        "boundary": "same-parameter seven-day no-advection control, monthly linear inflow",
        "rho_kg_m3": 1025.0,
        "cp_j_kg_k": 3990.0,
        "schema": "sst-comparison-f32-v4",
    }


def identity(root, settings, static_identity, engine):
    files = [
        p
        for folder in ["core", "physics", "data", "forcing"]
        for p in (root / "src/ssta_model" / folder).glob("*")
        if p.suffix in [".py", ".c"]
    ]
    files.append(root / "src/ssta_model/interactive_preview.py")
    return cache_identity(
        {
            "settings": settings,
            "static": static_identity,
            "engine": engine,
            "code": {str(p.relative_to(root)): checksum(p) for p in files},
            "numpy": np.__version__,
            "scipy": version("scipy"),
            "python": sys.version.split()[0],
        }
    )


def verify_result(folder, expected=None):
    try:
        record = json.loads((folder / "integrity.json").read_text())
        if expected and record["identity"] != expected:
            return False
        if not all(
            (folder / name).is_file() and checksum(folder / name) == digest
            for name, digest in record["files"].items()
        ):
            return False
        for prefix in ["display", "display/control"]:
            manifest = json.loads((folder / prefix / "manifest.json").read_text())
            expected_months = (
                np.arange("1979-01", "1981-01", dtype="datetime64[M]")
                .astype(str)
                .tolist()
            )
            n = len(manifest["grid"]["cells"])
            if (
                manifest["format"] != "sst-comparison-f32-v4"
                or manifest["months"] != expected_months
                or len(manifest["frames"]) != 24
            ):
                return False
            for i, frame in enumerate(manifest["frames"]):
                if (
                    frame["file"] != f"frames/{i:04d}.bin"
                    or (folder / prefix / frame["file"]).stat().st_size != n * 8
                ):
                    return False
        return True
    except (OSError, KeyError, ValueError, TypeError):
        return False


def execute_preview(root, folder, settings):
    """Keep API responsive and scientific IO in one single-threaded child process."""
    (folder / "request.json").write_text(json.dumps(settings, indent=2))
    with (folder / "execution.log").open("w") as stream:
        process = subprocess.run(
            [
                sys.executable,
                "-m",
                "ssta_model.interactive_preview",
                str(root),
                str(folder),
            ],
            cwd=root,
            env={
                **os.environ,
                "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
            },
            stdout=stream,
            stderr=subprocess.STDOUT,
        )
    if process.returncode:
        raise RuntimeError(
            "Preview failed: " + (folder / "execution.log").read_text()[-4000:]
        )
    if not verify_result(folder):
        raise RuntimeError("Preview result integrity validation failed")


def run_preview(root, folder, settings):
    started = perf_counter()
    root, folder = Path(root), Path(folder)
    settings = parameters(
        settings["gamma_w_m2_k"], settings["kappa_m2_s"], settings["advection"]
    )
    cache, manifest, preparation = prepare_cache(root)
    timings = {"static_cache": preparation}
    kernel = None
    acceleration = {"engine": "numpy"}
    if shutil.which("cc"):
        kernel, acceleration = load_kernel(root / "runs/advection_kernel_cache")
        acceleration["engine"] = "c"
    # Compile timing is telemetry, not scientific identity.
    stable_engine = {
        k: v
        for k, v in acceleration.items()
        if k not in ["compiled", "compile_load_seconds"]
    }
    run_identity = identity(root, settings, manifest["identity"], stable_engine)
    for _, prior, state in completed_runs(root / "runs/interactive_damping"):
        if (
            prior != folder
            and state.get("mode") == "preview"
            and verify_result(prior, run_identity)
        ):
            for name in ["model", "display"]:
                shutil.copytree(prior / name, folder / name)
            shutil.copyfile(prior / "integrity.json", folder / "integrity.json")
            summary = {
                "identity": run_identity,
                "parameters": settings,
                "cached_from": prior.name,
                "total_seconds": perf_counter() - started,
                "timings": timings,
            }
            (folder / "summary.json").write_text(json.dumps(summary, indent=2))
            return summary
    states = {}
    controls = {}
    data_by_hemisphere = {}
    weights = {}
    diagnostics = {}
    timings.update(
        load_setup=0.0, matched_control=0.0, advection_model=0.0, monthly_output=0.0
    )
    (folder / "model").mkdir()
    months = np.arange("1979-01", "1981-01", dtype="datetime64[M]")
    for hemisphere in ["north", "south"]:
        clock = perf_counter()
        data, geometry, weights[hemisphere] = load_cached(cache, hemisphere)
        data_by_hemisphere[hemisphere] = data
        stepper = diffusion_stepper(
            geometry, data, settings["gamma_w_m2_k"], settings["kappa_m2_s"]
        )
        grid = (
            MaskedMUSCL(
                data["area"] * data["H"],
                data["core"],
                data["east"],
                data["south"],
                kernel=kernel,
            )
            if settings["advection"]
            else None
        )
        timings["load_setup"] += perf_counter() - clock
        clock = perf_counter()
        control = [data["initial"].copy()]
        control_diagnostics = []
        for i, month in enumerate(months[1:], 1):
            forcing = np.einsum("k,kij->ij", data["pcs"][i], data["beta"])
            current, info = advance_month(
                data,
                stepper,
                None,
                control[-1],
                forcing,
                month,
                settings["gamma_w_m2_k"],
            )
            control.append(current)
            control_diagnostics.append(info)
        timings["matched_control"] += perf_counter() - clock
        current = data["initial"].copy()
        model = [current.astype("f4")]
        records = []
        clock = perf_counter()
        if grid is None:
            model = [a.astype("f4") for a in control]
            records = control_diagnostics
        else:
            for i, month in enumerate(months[1:], 1):
                forcing = np.einsum("k,kij->ij", data["pcs"][i], data["beta"])
                current, info = advance_month(
                    data,
                    stepper,
                    grid,
                    current,
                    forcing,
                    month,
                    settings["gamma_w_m2_k"],
                    control[i - 1],
                    control[i],
                )
                model.append(current.astype("f4"))
                records.append(info)
        timings["advection_model"] += perf_counter() - clock
        states[hemisphere] = np.stack(model)
        controls[hemisphere] = np.asarray(control, dtype="f4")
        diagnostics[hemisphere] = {"model": records, "control": control_diagnostics}
        clock = perf_counter()
        output = xr.Dataset(
            {
                "sst_anomaly": (("time", "latitude", "longitude"), states[hemisphere]),
                "control": (("time", "latitude", "longitude"), controls[hemisphere]),
                **{
                    k: (
                        ("latitude", "longitude"),
                        data[k].astype("i1") if k in ["active", "core"] else data[k],
                    )
                    for k in [
                        "H",
                        "area",
                        "active",
                        "core",
                        "active_fraction",
                        "ocean_fraction",
                    ]
                },
            },
            coords={
                "time": (months + 1).astype("datetime64[ns]"),
                "latitude": data["latitude"],
                "longitude": data["longitude"],
                "month": ("time", months.astype(str)),
            },
            attrs={
                "parameters_json": json.dumps(settings),
                "identity": run_identity,
                "initialization": "January ERA5 state at February 1; February is first integrated month",
            },
        )
        output.sst_anomaly.attrs["units"] = output.control.attrs["units"] = "K"
        output.control.attrs["advection"] = (
            "disabled; same gamma, kappa, initialization and forcing as paired model"
        )
        output.H.attrs["units"] = "m"
        output.area.attrs["units"] = "m2"
        output.to_netcdf(
            folder / "model" / f"{hemisphere}.nc",
            encoding={k: {"zlib": True, "complevel": 1} for k in output.data_vars},
        )
        timings["monthly_output"] += perf_counter() - clock
    clock = perf_counter()
    export_preview(
        root,
        folder,
        cache,
        states,
        controls,
        data_by_hemisphere,
        weights,
        settings,
        run_identity,
    )
    timings["display_export"] = perf_counter() - clock
    files = {
        str(p.relative_to(folder)): checksum(p)
        for directory in [folder / "model", folder / "display"]
        for p in directory.rglob("*")
        if p.is_file()
    }
    (folder / "integrity.json").write_text(
        json.dumps({"identity": run_identity, "files": files}, indent=2)
    )
    if not verify_result(folder, run_identity):
        raise RuntimeError("Preview completion checks failed")
    summary = {
        "identity": run_identity,
        "parameters": settings,
        "timings": timings,
        "acceleration": acceleration,
        "diagnostics": diagnostics,
        "total_seconds": perf_counter() - started,
        "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "product_bytes": sum(
            p.stat().st_size for p in folder.rglob("*") if p.is_file()
        ),
    }
    (folder / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


def export_preview(
    root, folder, cache, states, controls, data, weights, settings, run_identity
):
    historical = json.loads(
        (root / "frontend/public/data/era5_comparison/manifest.json").read_text()
    )
    era = np.load(cache / "era5.npy")
    denominator = np.load(cache / "display_area.npy")
    name = f"0.5° interactive preview · γ={settings['gamma_w_m2_k']:g} W m⁻² K⁻¹ · κ={settings['kappa_m2_s']:g} m²/s · advection {'on' if settings['advection'] else 'off'}"
    coverage = sum(weights[h] @ data[h]["core"].ravel().astype(float) for h in weights)
    if not settings["advection"]:
        coverage[:] = 0
    np.divide(coverage, denominator, out=coverage, where=denominator > 0)
    coverage[denominator == 0] = np.nan
    for prefix, fields in [("display", states), ("display/control", controls)]:
        destination = folder / prefix
        (destination / "frames").mkdir(parents=True)
        frames = []
        for i in range(24):
            if not all(
                np.isfinite(fields[h][i][data[h]["active"]]).all() for h in weights
            ):
                raise ValueError(
                    "Missing active SST cannot be exported as a completed preview"
                )
            value = sum(
                weights[h] @ np.where(data[h]["active"], fields[h][i], 0).ravel()
                for h in weights
            )
            np.divide(value, denominator, out=value, where=denominator > 0)
            value[denominator == 0] = np.nan
            binary = np.stack([value, era[i]]).astype("<f4").tobytes()
            path = destination / f"frames/{i:04d}.bin"
            path.write_bytes(binary)
            frames.append({"file": f"frames/{i:04d}.bin", "sha256": checksum(path)})
        shutil.copyfile(
            root / "frontend/public/data/era5_comparison/depth.bin",
            destination / "depth.bin",
        )
        coverage.astype("<f4").tofile(destination / "coverage.bin")
        manifest = {
            **historical,
            "frames": frames,
            "name": name + (" · matched control" if prefix.endswith("control") else ""),
            "description": name
            + ". Preview approximates spatial dynamics; seven-day surface-then-advection coupling, monthly parameter-matched control inflow. Wet-footprint overlap to unchanged viewer geometry.",
            "parameters": settings,
            "role": "matched_no_advection_control"
            if prefix.endswith("control")
            else "preview_model",
            "control_parameters": {**settings, "advection": False},
            "configuration_identity": run_identity,
            "depthDescription": historical["depthDescription"]
            + " Unchanged native-H reference display; preview uses volume-consistent coarse H.",
            **{
                key: historical[key][:24]
                for key in ["months", "timestamps", "frameLabels"]
            },
        }
        manifest.pop("source_sha256", None)
        (destination / "manifest.json").write_text(
            json.dumps(manifest, separators=(",", ":"), allow_nan=False)
        )


if __name__ == "__main__":
    run_preview(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        json.loads((Path(sys.argv[2]) / "request.json").read_text()),
    )
