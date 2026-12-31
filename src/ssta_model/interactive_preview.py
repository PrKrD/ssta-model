"""Fixed two-year interactive preview, using the existing scientific operators."""

import json
import math
import os
import resource
import shutil
import subprocess
import sys
import tomllib
from importlib.metadata import version
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.obduction import CLOSURE, load_obduction, prepare_obduction
from ssta_model.data.prepare import checksum
from ssta_model.data.preview import cache_identity
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.experiment_history import current_history
from ssta_model.interactive import DEFAULT_GAMMA, validate_gamma
from ssta_model.interactive_storage import completed_runs
from ssta_model.paths import cache_root, interactive_root
from ssta_model.physics.masked_advection import MaskedMUSCL


def parameters(
    gamma=DEFAULT_GAMMA,
    kappa=1000.0,
    advection=True,
    obduction=False,
    ekman_forcing="mean",
    ekman_mean_gradient=False,
    atmospheric_forcing=True,
    obduction_scheme=None,
    max_coupling_days=7,
):
    gamma = validate_gamma(gamma)
    if (
        type(kappa) not in (int, float)
        or not math.isfinite(kappa)
        or not 0 <= kappa <= 5000
    ):
        raise ValueError("Diffusivity must be a finite number from 0 to 5000 m2/s")
    if type(advection) is not bool:
        raise ValueError("Advection must be boolean")
    if type(obduction) is not bool:
        raise ValueError("Obduction must be boolean")
    if type(ekman_mean_gradient) is not bool or type(atmospheric_forcing) is not bool:
        raise ValueError("Heat forcing switches must be boolean")
    if ekman_forcing not in ("mean", "pc"):
        raise ValueError("Ekman circulation must be mean or pc")
    if obduction_scheme is None:
        obduction_scheme = "paired" if advection or ekman_forcing == "pc" else "legacy"
    if obduction_scheme not in ("paired", "legacy"):
        raise ValueError("Obduction scheme must be paired or legacy")
    if (
        obduction
        and obduction_scheme == "legacy"
        and (advection or ekman_forcing == "pc")
    ):
        raise ValueError("Combined or variable circulation requires paired obduction")
    if (
        type(max_coupling_days) not in (int, float)
        or not math.isfinite(max_coupling_days)
        or not 1 <= max_coupling_days <= 7
    ):
        raise ValueError("Coupling days must be finite from 1 to 7")
    from ssta_model.physics.paired_exchange import CLOSURE as PAIRED_CLOSURE

    return {
        "ekman_mean_gradient": ekman_mean_gradient,
        "atmospheric_forcing": atmospheric_forcing,
        "obduction_scheme": obduction_scheme,
        "mode": "preview",
        "ekman_forcing": ekman_forcing,
        "gamma_w_m2_k": gamma,
        "kappa_m2_s": float(kappa),
        "advection": advection,
        "obduction": obduction,
        "obduction_closure": (
            PAIRED_CLOSURE if obduction_scheme == "paired" else CLOSURE
        )
        if obduction
        else "disabled",
        "resolution_degrees": 0.5,
        "start_month": "1979-01",
        "end_month": "1980-12",
        "max_coupling_days": float(max_coupling_days),
        "cfl": 0.25,
        "split_order": "surface_then_advection",
        "boundary": "same-source same-coupling no-advection/no-obduction control, monthly linear inflow",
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


def verify_result(folder, expected=None, *, legacy=False):
    """Allow unbound old diagnostics only for explicit historical inspection."""
    try:
        record = json.loads((folder / "integrity.json").read_text())
        if expected and record["identity"] != expected:
            return False
        if not legacy and not {"summary_sha256", "months"} <= record.keys():
            return False
        summary = json.loads((folder / "summary.json").read_text())
        settings = summary["parameters"]
        if summary["identity"] != record["identity"]:
            return False
        end = "1984-02" if settings.get("mode") == "baseline" else "1981-01"
        dates = np.arange("1979-01", end, dtype="datetime64[M]")
        expected_months = dates.astype(str).tolist()
        if (
            settings["start_month"] != expected_months[0]
            or settings["end_month"] != expected_months[-1]
            or record.get("months", expected_months) != expected_months
        ):
            return False
        names = {"model/north.nc", "model/south.nc"}
        layers = {"depth.bin", "coverage.bin"}
        if settings["obduction"]:
            layers.add("obduction_coverage.bin")
            if settings.get("obduction_scheme") == "legacy":
                layers.add("obduction_gamma.bin")
        for prefix in ("display", "display/control"):
            names.update(f"{prefix}/{name}" for name in layers | {"manifest.json"})
            names.update(f"{prefix}/frames/{i:04d}.bin" for i in range(len(dates)))
        actual = {
            str(p.relative_to(folder))
            for d in ("model", "display")
            for p in (folder / d).rglob("*")
            if p.is_file()
        }
        if (
            actual != names
            or set(record["files"]) != names
            or any(checksum(folder / k) != record["files"][k] for k in names)
        ):
            return False
        if (
            "summary_sha256" in record
            and checksum(folder / "summary.json") != record["summary_sha256"]
        ):
            return False
        for h in ("north", "south"):
            if "summary_sha256" in record and any(
                len(summary["diagnostics"][h][role]) != len(dates) - 1
                for role in ("model", "control")
            ):
                return False
            with xr.open_dataset(folder / "model" / f"{h}.nc") as model:
                if (
                    model.attrs["identity"] != record["identity"]
                    or json.loads(model.attrs["parameters_json"]) != settings
                    or not np.array_equal(
                        model.month.values.astype(str), expected_months
                    )
                    or not np.array_equal(
                        model.time.values, (dates + 1).astype("datetime64[ns]")
                    )
                ):
                    return False
                if not {"sst_anomaly", "control", "H", "active", "area", "core"} <= set(
                    model
                ):
                    return False
                required = {"sst_anomaly", "control"}
                if settings["obduction"]:
                    required.update(
                        {"obduction_lambda", "obduction_gamma"}
                        if settings.get("obduction_scheme") == "legacy"
                        else {
                            "paired_lambda",
                            "paired_supported",
                            "paired_boundary_adjacent",
                            "paired_up_m3_s",
                            "paired_down_m3_s",
                            "paired_S_u",
                            "paired_divergence_m3_s",
                        }
                    )
                if settings.get("ekman_mean_gradient") and not any(
                    k.startswith("ekman_mean_gradient_") for k in model
                ):
                    return False
                if not required <= set(model):
                    return False
                if "summary_sha256" in record and (
                    any(
                        model[k].dims != ("time", "latitude", "longitude")
                        for k in ("sst_anomaly", "control", "control_boundary")
                    )
                    or model.control_boundary.dtype != np.float64
                    or model.control_boundary.attrs.get("origin") != "computed-f64-v2"
                ):
                    return False
        for prefix in ["display", "display/control"]:
            manifest = json.loads((folder / prefix / "manifest.json").read_text())
            n = len(manifest["grid"]["cells"])
            if (
                not n
                or (
                    "summary_sha256" in record
                    and manifest["timestamps"]
                    != [f"{month}-01T00:00:00Z" for month in dates + 1]
                )
                or manifest["configuration_identity"] != record["identity"]
                or manifest["parameters"] != settings
                or manifest["role"]
                != (
                    "preview_model"
                    if prefix == "display"
                    else "matched_no_advection_control"
                )
                or any((folder / prefix / k).stat().st_size != 4 * n for k in layers)
                or manifest["format"] != "sst-comparison-f32-v4"
                or manifest["months"] != expected_months
                or len(manifest["frames"]) != len(expected_months)
            ):
                return False
            for i, frame in enumerate(manifest["frames"]):
                if (
                    frame["file"] != f"frames/{i:04d}.bin"
                    or frame["sha256"] != record["files"][prefix + "/" + frame["file"]]
                    or (folder / prefix / frame["file"]).stat().st_size != n * 8
                ):
                    return False
        return True
    except (OSError, KeyError, ValueError, TypeError, AttributeError, IndexError):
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


def control_identity(root, settings, static_identity):
    paths = [
        "core/diffusion.py",
        "core/coupling.py",
        "core/preview.py",
        "core/integration.py",
        "physics/horizontal_diffusion.py",
        "forcing/historical.py",
        "data/preview.py",
        "data/runtime.py",
    ]
    keys = [
        "gamma_w_m2_k",
        "kappa_m2_s",
        "rho_kg_m3",
        "cp_j_kg_k",
        "resolution_degrees",
        "max_coupling_days",
        "start_month",
        "end_month",
        "ekman_mean_gradient",
        "ekman_mean_gradient_identity",
        "atmospheric_forcing",
    ]
    return cache_identity(
        {
            "schema": "float64-monthly-matched-control-v2",
            "adapter": checksum(root / "src/ssta_model/interactive_preview.py"),
            "static": static_identity,
            "parameters": {k: settings.get(k) for k in keys},
            "code": {p: checksum(root / "src/ssta_model" / p) for p in paths},
            "numpy": np.__version__,
            "scipy": version("scipy"),
            "python": sys.version.split()[0],
        }
    )


def reusable_control(root, data, settings, static_identity, hemisphere):
    """Reuse only checked complete controls; old registration requires input proof.

    A fresh February bitwise check guards the unchanged no-ocean solver path.
    No float32 control state is used to advance the obduction model.
    """
    # Enabled controls must contain exactly the same extra source. No old control
    # lacking that term may supply boundary inflow.
    if (
        settings.get("ekman_mean_gradient")
        or not settings.get("atmospheric_forcing", True)
        or settings["max_coupling_days"] != 7
    ):
        return None
    registration = root / "configs/obduction_only.toml"
    legacy = {}
    if registration.exists():
        legacy = tomllib.loads(registration.read_text()).get("control_reuse", {})
    for _, folder, state in completed_runs(interactive_root(root)):
        if not current_history(root, state):
            continue
        if state.get("mode") != "preview":
            continue
        summary_path = folder / "summary.json"
        if not summary_path.exists():
            continue
        summary = json.loads(summary_path.read_text())
        source_static = summary.get("static_identity")
        if not source_static and folder.name == legacy.get("run_id"):
            evidence = root / legacy["static_validation"]
            if evidence.exists():
                source_static = json.loads(evidence.read_text()).get("static_identity")
        if source_static != static_identity or summary.get(
            "control_identity"
        ) != control_identity(root, settings, static_identity):
            continue
        if not verify_result(folder):
            continue
        path = folder / "model" / f"{hemisphere}.nc"
        if not path.exists():
            continue
        with xr.open_dataset(path) as source:
            p = json.loads(source.attrs["parameters_json"])
            keys = [
                "gamma_w_m2_k",
                "kappa_m2_s",
                "rho_kg_m3",
                "cp_j_kg_k",
                "resolution_degrees",
                "max_coupling_days",
                "start_month",
                "end_month",
            ]
            if any(p.get(k) != settings[k] for k in keys):
                continue
            if not (
                np.array_equal(source.H, data["H"], equal_nan=True)
                and np.array_equal(source.area, data["area"])
                and np.array_equal(source.active.values == 1, data["active"])
                and np.array_equal(source.latitude, data["latitude"])
                and np.array_equal(source.longitude, data["longitude"])
                and np.array_equal(
                    source.month.values.astype(str),
                    np.arange("1979-01", "1981-01", dtype="datetime64[M]").astype(str),
                )
            ):
                continue
            if (
                "control_boundary" not in source
                or source.control_boundary.dtype != np.float64
                or source.control_boundary.attrs.get("origin") != "computed-f64-v2"
            ):
                continue
            values = source.control_boundary.values.copy()
            if not np.array_equal(
                np.isfinite(values), np.broadcast_to(data["active"], values.shape)
            ):
                continue
        expected_initial = data["initial"]
        if not np.array_equal(values[0], expected_initial, equal_nan=True):
            continue
        # Rebuild only the first month as a bounded solver-compatibility check.
        _, geometry, _ = load_cached(
            cache_root(root) / "preview" / static_identity, hemisphere
        )
        stepper = diffusion_stepper(
            geometry, data, settings["gamma_w_m2_k"], settings["kappa_m2_s"]
        )
        forcing = np.einsum("k,kij->ij", data["pcs"][1], data["beta"])
        check, _ = advance_month(
            data,
            stepper,
            None,
            data["initial"],
            forcing,
            "1979-02",
            settings["gamma_w_m2_k"],
        )
        if not np.array_equal(
            check,
            values[1],
            equal_nan=True,
        ):
            continue
        return (
            list(values),
            summary["diagnostics"][hemisphere]["control"],
            {
                "run_id": folder.name,
                "sha256": checksum(path),
                "static_identity": static_identity,
                "february_bitwise_match_precision": "float64",
                "control_identity": summary["control_identity"],
                "control_physics": "forcing, air-sea damping and diffusion only",
            },
        )
    return None


def run_preview(root, folder, settings, *, history=None, scientific_float64=False):
    started = perf_counter()
    root, folder = Path(root), Path(folder)
    settings = parameters(
        settings["gamma_w_m2_k"],
        settings["kappa_m2_s"],
        settings["advection"],
        settings.get("obduction", False),
        settings.get("ekman_forcing", "mean"),
        settings.get("ekman_mean_gradient", False),
        settings.get("atmospheric_forcing", True),
        settings.get("obduction_scheme"),
        settings.get("max_coupling_days", 7),
    )
    months = np.arange("1979-01", "1981-01", dtype="datetime64[M]")
    if history is not None:
        months = history["months"]
        if not np.array_equal(
            months, np.arange("1979-01", "1984-02", dtype="datetime64[M]")
        ):
            raise ValueError(
                "Baseline requires exactly 61 monthly states, ending February 1, 1984"
            )
        settings.update(
            mode="baseline",
            name="📌 Baseline SST",
            end_month=str(months[-1]),
            history_identity=history["identity"],
        )
    state_dtype = "f8" if scientific_float64 else "f4"
    if scientific_float64:
        settings["scientific_storage"] = "float64"
    cache, manifest, preparation = prepare_cache(root)
    timings = {"static_cache": preparation}
    variable_folder = None
    if settings["ekman_forcing"] == "pc" and (
        settings["advection"] or settings["obduction"]
    ):
        from ssta_model.data.wind_stress import prepare_faces

        variable_folder, wind_manifest = prepare_faces(
            root, cache, manifest["identity"]
        )
        settings["pc_ekman_identity"] = wind_manifest["identity"]
    heating_folder = None
    if settings["ekman_mean_gradient"]:
        from ssta_model.data.ekman_mean_gradient import prepare_heating

        clock = perf_counter()
        heating_folder, heating_manifest = prepare_heating(
            root, cache, manifest["identity"]
        )
        settings["ekman_mean_gradient_identity"] = heating_manifest["identity"]
        timings["ekman_mean_gradient_preparation"] = perf_counter() - clock
    kernel = None
    acceleration = {"engine": "numpy"}
    obduction_folder = None
    if settings["obduction"] and settings["obduction_scheme"] == "legacy":
        clock = perf_counter()
        obduction_folder, obduction_manifest = prepare_obduction(
            root, cache, manifest["identity"]
        )
        settings["obduction_identity"] = obduction_manifest["identity"]
        timings["obduction_preparation"] = perf_counter() - clock
    if settings["advection"] and shutil.which("cc"):
        kernel, acceleration = load_kernel(root / "runs/advection_kernel_cache")
        acceleration["engine"] = "c"
    # Compile timing is telemetry, not scientific identity.
    stable_engine = {
        k: v
        for k, v in acceleration.items()
        if k not in ["compiled", "compile_load_seconds"]
    }
    run_identity = identity(root, settings, manifest["identity"], stable_engine)
    for _, prior, state in completed_runs(interactive_root(root)):
        if not current_history(root, state):
            continue
        if (
            prior != folder
            and state.get("mode") == "preview"
            and verify_result(prior, run_identity)
        ):
            for name in ["model", "display"]:
                shutil.copytree(prior / name, folder / name)

            summary = {
                **json.loads((prior / "summary.json").read_text()),
                "identity": run_identity,
                "parameters": settings,
                "cached_from": prior.name,
                "total_seconds": perf_counter() - started,
                "timings": timings,
            }
            (folder / "summary.json").write_text(json.dumps(summary, indent=2))
            record = json.loads((prior / "integrity.json").read_text())
            record["summary_sha256"] = checksum(folder / "summary.json")
            (folder / "integrity.json").write_text(json.dumps(record, indent=2))
            if not verify_result(folder, run_identity):
                raise RuntimeError("Invalid preview copy")
            return summary
    states = {}
    controls = {}
    data_by_hemisphere = {}
    weights = {}
    diagnostics = {}
    control_sources = {}
    timings.update(
        load_setup=0.0, matched_control=0.0, advection_model=0.0, monthly_output=0.0
    )
    (folder / "model").mkdir()
    operators = {}
    for hemisphere in ["north", "south"]:
        clock = perf_counter()
        data, geometry, weights[hemisphere] = load_cached(cache, hemisphere)
        if history is not None:
            np.testing.assert_array_equal(
                history[hemisphere + "_pcs"][:24], data["pcs"]
            )
            data["pcs"] = history[hemisphere + "_pcs"]
        data_by_hemisphere[hemisphere] = data
        heating = None
        if heating_folder is not None:
            from ssta_model.data.ekman_mean_gradient import load_heating

            heating = load_heating(heating_folder, hemisphere, heating_manifest)
            data["ekman_mean_gradient_support_fraction"] = heating["support_fraction"]
        wind = None
        if variable_folder is not None:
            from ssta_model.data.wind_stress import load_faces

            wind = load_faces(variable_folder, hemisphere)
            np.testing.assert_array_equal(wind["core"], data["core"])
        stepper = diffusion_stepper(
            geometry, data, settings["gamma_w_m2_k"], settings["kappa_m2_s"]
        )
        paired = settings["obduction"] and settings["obduction_scheme"] == "paired"
        grid = (
            MaskedMUSCL(
                data["area"] * data["H"],
                data["core"],
                data["east"],
                data["south"],
                kernel=kernel,
                connectivity=data["connectivity"],
            )
            if settings["advection"] or paired
            else None
        )
        if grid is not None:
            operators[hemisphere] = [grid.operator_identity()]
        timings["load_setup"] += perf_counter() - clock
        clock = perf_counter()
        reused = reusable_control(
            root,
            data,
            settings,
            manifest["identity"],
            hemisphere,
        )
        control_sources[hemisphere] = reused[2] if reused else None
        if reused:
            control, control_diagnostics, _ = reused
        else:
            control = [data["initial"].copy()]
            control_diagnostics = []
            for i, month in enumerate(months[1:], 1):
                forcing = (
                    np.einsum("k,kij->ij", data["pcs"][i], data["beta"])
                    if settings["atmospheric_forcing"]
                    else np.zeros_like(data["H"])
                )
                extra = (
                    None
                    if heating is None
                    else np.einsum("k,kij->ij", data["pcs"][i], heating["coefficient"])
                )
                current, info = advance_month(
                    data,
                    stepper,
                    None,
                    control[-1],
                    forcing,
                    month,
                    settings["gamma_w_m2_k"],
                    ekman_mean_gradient=extra,
                    max_days=settings["max_coupling_days"],
                )
                control.append(current)
                control_diagnostics.append(info)
        timings["matched_control"] += perf_counter() - clock
        if settings["obduction"] and not paired:
            data.update(load_obduction(obduction_folder, hemisphere))
            applied = np.where(
                data["obduction_supported"], data["obduction_lambda"], 0.0
            )
            stepper = diffusion_stepper(
                geometry,
                data,
                settings["gamma_w_m2_k"],
                settings["kappa_m2_s"],
                applied,
            )
        current = data["initial"].copy()
        model = [current.astype(state_dtype)]
        records = []
        exchange_maps = []
        clock = perf_counter()
        if grid is None and not settings["obduction"]:
            model = [a.astype(state_dtype) for a in control]
            records = control_diagnostics
        else:
            for i, month in enumerate(months[1:], 1):
                forcing = (
                    np.einsum("k,kij->ij", data["pcs"][i], data["beta"])
                    if settings["atmospheric_forcing"]
                    else np.zeros_like(data["H"])
                )
                extra = (
                    None
                    if heating is None
                    else np.einsum("k,kij->ij", data["pcs"][i], heating["coefficient"])
                )
                if wind is not None:
                    from ssta_model.data.wind_stress import monthly_faces

                    east, south = monthly_faces(
                        wind, data["pcs"][i], data["east"], data["south"]
                    )
                    grid = MaskedMUSCL(
                        data["area"] * data["H"],
                        data["core"],
                        east,
                        south,
                        kernel=kernel,
                        connectivity=data["connectivity"],
                    )
                    operators[hemisphere].append(grid.operator_identity())
                exchange = None
                if paired:
                    from ssta_model.physics.paired_exchange import paired_exchange

                    exchange = paired_exchange(grid, data["area"], data["H"])
                    exchange_maps.append(exchange)
                    applied = np.where(exchange["supported"], exchange["lambda"], 0.0)
                    stepper = diffusion_stepper(
                        geometry,
                        data,
                        settings["gamma_w_m2_k"],
                        settings["kappa_m2_s"],
                        applied,
                    )
                current, info = advance_month(
                    dict(data, east=east, south=south) if wind is not None else data,
                    stepper,
                    grid if settings["advection"] else None,
                    current,
                    forcing,
                    month,
                    settings["gamma_w_m2_k"],
                    control[i - 1],
                    control[i],
                    ekman_mean_gradient=extra,
                    max_days=settings["max_coupling_days"],
                    paired_exchange=exchange,
                )
                model.append(current.astype(state_dtype))
                records.append(info)
        timings["advection_model"] += perf_counter() - clock
        states[hemisphere] = np.stack(model)
        controls[hemisphere] = np.asarray(control, dtype=state_dtype)
        diagnostics[hemisphere] = {"model": records, "control": control_diagnostics}
        clock = perf_counter()
        output = xr.Dataset(
            {
                "sst_anomaly": (("time", "latitude", "longitude"), states[hemisphere]),
                "control": (("time", "latitude", "longitude"), controls[hemisphere]),
                "control_boundary": (
                    ("time", "latitude", "longitude"),
                    np.asarray(control, dtype="f8"),
                ),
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
                **{
                    k: (
                        ("latitude", "longitude"),
                        value.astype("i1") if value.dtype == bool else value,
                    )
                    for k, value in data.items()
                    if k.startswith(("obduction_", "ekman_mean_gradient_"))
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
        output.control.attrs["obduction"] = "disabled"
        output.control_boundary.attrs.update(
            origin="computed-f64-v2",
            units="K",
            role="Float64 matched-control monthly states for identical prescribed inflow; no extra months",
        )
        output.H.attrs["units"] = "m"
        output.area.attrs["units"] = "m2"
        if heating is not None:
            from ssta_model.data.ekman_mean_gradient import BACKGROUND, POLICY

            output.attrs["ekman_mean_gradient_background"] = BACKGROUND
            output.attrs["ekman_mean_gradient_policy"] = POLICY
            output.ekman_mean_gradient_support_fraction.attrs.update(
                units="1", definition=POLICY
            )
            output["ekman_mean_gradient_forcing"] = (
                ("time", "latitude", "longitude"),
                np.stack(
                    [np.full_like(data["H"], np.nan)]
                    + [
                        np.einsum("k,kij->ij", pc, heating["coefficient"])
                        for pc in data["pcs"][1 : len(months)]
                    ]
                ),
            )
            output.ekman_mean_gradient_forcing.attrs.update(
                units="W m-2",
                definition="Effective horizontal transport heating; not atmospheric turbulent flux",
                background=BACKGROUND,
                missing="January initialization has no integrated source; unsupported locations missing, omitted only in solver",
            )
        if paired:
            from ssta_model.physics.paired_exchange import CLOSURE as PAIRED_CLOSURE

            for key, units in [
                ("lambda", "s-1"),
                ("S_u", "m s-1"),
                ("divergence_m3_s", "m3 s-1"),
                ("up_m3_s", "m3 s-1"),
                ("down_m3_s", "m3 s-1"),
            ]:
                output[f"paired_{key}"] = (
                    ("time", "latitude", "longitude"),
                    np.stack(
                        [np.full_like(data["H"], np.nan)]
                        + [e[key] for e in exchange_maps]
                    ),
                )
                output[f"paired_{key}"].attrs.update(
                    units=units,
                    definition=PAIRED_CLOSURE,
                    missing="Initialization not integrated; unsupported ocean remains missing",
                )
            output["paired_supported"] = (
                ("latitude", "longitude"),
                exchange_maps[0]["supported"].astype("i1"),
            )
            output.paired_supported.attrs.update(
                units="1", definition="actual fixed complete horizontal transport core"
            )
            output["paired_boundary_adjacent"] = (
                ("time", "latitude", "longitude"),
                np.stack(
                    [np.zeros_like(data["core"], dtype="i1")]
                    + [e["boundary_adjacent"].astype("i1") for e in exchange_maps]
                ),
            )
            output.paired_boundary_adjacent.attrs.update(
                units="1",
                definition="Cells touching actual nonzero artificial open transport faces; January has no integrated exchange",
            )
            data["obduction_supported"] = exchange_maps[0]["supported"]
        if settings["obduction"] and not paired:
            output.obduction_lambda.attrs.update(
                units="s-1",
                definition=CLOSURE,
                missing="unsupported, omitted from solver; not physical zero",
            )
            output.obduction_gamma.attrs["units"] = "W m-2 K-1"
            for key in [
                "obduction_supported",
                "obduction_unsupported",
                "obduction_positive",
                "obduction_zero",
                "obduction_support_fraction",
            ]:
                output[key].attrs["units"] = "1"
        output.to_netcdf(
            folder / "model" / f"{hemisphere}.nc",
            encoding={k: {"zlib": True, "complevel": 1} for k in output.data_vars},
        )
        timings["monthly_output"] += perf_counter() - clock
    if settings["obduction"]:
        timings["obduction_model"] = timings["advection_model"]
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
        history=history,
    )
    timings["display_export"] = perf_counter() - clock
    files = {
        str(p.relative_to(folder)): checksum(p)
        for directory in [folder / "model", folder / "display"]
        for p in directory.rglob("*")
        if p.is_file()
    }
    summary = {
        "identity": run_identity,
        "parameters": settings,
        "timings": timings,
        "acceleration": acceleration,
        "advection_kernel_invoked": settings["advection"],
        "masked_advection": operators,
        "diagnostics": diagnostics,
        "matched_control_sources": control_sources,
        "static_identity": manifest["identity"],
        "control_identity": control_identity(root, settings, manifest["identity"]),
        "total_seconds": perf_counter() - started,
        "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "product_bytes": sum(
            p.stat().st_size for p in folder.rglob("*") if p.is_file()
        ),
    }
    (folder / "summary.json").write_text(json.dumps(summary, indent=2))
    (folder / "integrity.json").write_text(
        json.dumps(
            {
                "identity": run_identity,
                "files": files,
                "summary_sha256": checksum(folder / "summary.json"),
                "months": months.astype(str).tolist(),
            },
            indent=2,
        )
    )
    if not verify_result(folder, run_identity):
        raise RuntimeError("Preview completion checks failed")
    return summary


def heating_description(settings):
    if not settings.get("ekman_mean_gradient"):
        return None
    from ssta_model.data.ekman_mean_gradient import BACKGROUND, POLICY

    return f"-rho cp M'_Ek dot grad(Tbar). {BACKGROUND}. {POLICY}"


def export_preview(
    root,
    folder,
    cache,
    states,
    controls,
    data,
    weights,
    settings,
    run_identity,
    *,
    history=None,
):
    from ssta_model.data.static_viewer import comparison_template

    months = None if history is None else history["months"]
    historical = comparison_template(root, months=months)
    era = np.load(cache / "era5.npy") if history is None else history["era5"]
    denominator = np.load(cache / "display_area.npy")
    name = f"0.5° interactive preview · γ={settings['gamma_w_m2_k']:g} W m⁻² K⁻¹ · κ={settings['kappa_m2_s']:g} m²/s · advection {'on' if settings['advection'] else 'off'}"
    if settings.get("name"):
        name = settings["name"]
    if settings.get("obduction"):
        name += " · " + (
            "paired net obduction"
            if settings.get("obduction_scheme") == "paired"
            else "legacy obduction only"
        )
    if not settings.get("atmospheric_forcing", True):
        name += " · turbulent forcing off"
    if settings.get("ekman_mean_gradient"):
        name += " · anomalous Ekman mean-temperature-gradient heating"
    if settings.get("ekman_forcing") == "pc":
        name += " · mean + PC-reconstructed monthly Ekman"
    coverage = sum(weights[h] @ data[h]["core"].ravel().astype(float) for h in weights)
    if not settings["advection"]:
        coverage[:] = 0
    np.divide(coverage, denominator, out=coverage, where=denominator > 0)
    coverage[denominator == 0] = np.nan
    obduction_coverage = None
    if settings.get("obduction"):
        supported_area = sum(
            weights[h] @ data[h]["obduction_supported"].ravel().astype(float)
            for h in weights
        )
        obduction_coverage = np.full_like(denominator, np.nan)
        np.divide(
            supported_area, denominator, out=obduction_coverage, where=denominator > 0
        )
        if settings.get("obduction_scheme") == "legacy":
            coefficient = sum(
                weights[h]
                @ np.where(
                    data[h]["obduction_supported"], data[h]["obduction_gamma"], 0.0
                ).ravel()
                for h in weights
            )
            gamma_obd = np.full_like(denominator, np.nan)
            np.divide(
                coefficient, supported_area, out=gamma_obd, where=supported_area > 0
            )
    for prefix, fields in [("display", states), ("display/control", controls)]:
        destination = folder / prefix
        (destination / "frames").mkdir(parents=True)
        frames = []
        for i in range(len(historical["months"])):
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
            root / "frontend/public/data/static/depth.bin",
            destination / "depth.bin",
        )
        coverage.astype("<f4").tofile(destination / "coverage.bin")
        if obduction_coverage is not None:
            obduction_coverage.astype("<f4").tofile(
                destination / "obduction_coverage.bin"
            )
            if settings.get("obduction_scheme") == "legacy":
                gamma_obd.astype("<f4").tofile(destination / "obduction_gamma.bin")
        manifest = {
            **historical,
            "frames": frames,
            "name": name + (" · matched control" if prefix.endswith("control") else ""),
            "description": name
            + (
                f". Zero subsurface temperature anomaly. Closure: {settings.get('obduction_closure')}. Monthly circulation; surface/diffusion/exchange then advection, coupling ≤{settings['max_coupling_days']:g} days. Unsupported exchange remains missing; artificial core edges affect rates. Provisional net coarse exchange is not native gross exchange or observational validation."
                if settings.get("obduction")
                else f". Preview approximates spatial dynamics; coupling ≤{settings['max_coupling_days']:g} days, surface then advection if enabled, monthly parameter-matched control inflow. Wet-footprint overlap to unchanged viewer geometry."
            ),
            "parameters": settings,
            "ekmanMeanGradientDescription": heating_description(settings),
            "obductionDescription": f"{settings.get('obduction_closure')}. Incoming subsurface temperature anomaly is zero, not absolute temperature. Unsupported exchange is missing. Paired net coarse exchange differs from native gross exchange."
            if settings.get("obduction")
            else None,
            "role": "matched_no_advection_control"
            if prefix.endswith("control")
            else "preview_model",
            "control_parameters": {
                **settings,
                "advection": False,
                "obduction": False,
                "obduction_closure": "disabled",
            },
            "configuration_identity": run_identity,
            "depthDescription": historical["depthDescription"]
            + " Unchanged native-H reference display; preview uses volume-consistent coarse H.",
            **{key: historical[key] for key in ["months", "timestamps", "frameLabels"]},
        }
        manifest.pop("source_sha256", None)
        if settings.get("obduction") and settings.get("obduction_scheme") == "legacy":
            finite_gamma = np.sort(gamma_obd[np.isfinite(gamma_obd)])
            manifest["obductionGammaPopulation"] = sorted(
                [
                    *finite_gamma[::64].tolist(),
                    float(finite_gamma.min()),
                    float(finite_gamma.max()),
                ]
            )
        (destination / "manifest.json").write_text(
            json.dumps(manifest, separators=(",", ":"), allow_nan=False)
        )


if __name__ == "__main__":
    run_preview(
        Path(sys.argv[1]),
        Path(sys.argv[2]),
        json.loads((Path(sys.argv[2]) / "request.json").read_text()),
    )
