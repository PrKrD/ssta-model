"""One restart-safe unchanged-physics1979–2018 B0-equivalent reference pair."""

import json
import os
import shutil
import socket
import tomllib
import uuid
from datetime import datetime, timezone
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.accepted_history import (
    AcceptedHistory,
    atomic_json,
    checked_path,
    exclusive_writer,
    file_records,
    pending,
    recover_or_compute,
    verify_files,
)
from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.analysis.recovered_baseline import case_summary
from ssta_model.argo_observations import write_dataset
from ssta_model.atmospheric_forcing_characterization import read
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records
from ssta_model.data.prepare import checksum
from ssta_model.expanded_annual_forcing import AnnualForcing, setup
from ssta_model.expanded_annual_forcing import config as annual_config
from ssta_model.fixed_layer_baseline import PROCESSES, MonthlyRunner, geometry_identity
from ssta_model.prescribed_subsurface_experiment import SOURCE_NAME, SubsurfaceSource
from ssta_model.zero_initialized_policy import comparison

CONFIG = "configs/v04l_long_historical_reference.toml"
OUT = "runs/scientific_analysis/v04l_long_historical_reference"
MONTHS = np.datetime64("1979-01", "M") + np.arange(480)
PHASES = ["L_control", "L0"]
HEMISPHERES = ["north", "south"]
REQUIRED = [
    "states.nc",
    "tendencies.nc",
    "execution.json",
    "performance.json",
    "budget.json",
    "physical_exchange.json",
    "solves.json",
    "stages.json",
    "monitor.json",
    "advection.json",
    "regional.json",
    "heat_content.json",
    "quadrature_roundoff.json",
    "local_histories.json",
]
RHO_CP = 1025 * 3990


def monthly_contract(root, out, months, verification_months, *, depth_case=False):
    """Derive L/N membership from the frozen schedule, never from a receipt."""

    def members(folder, names):
        paths = {str((folder / n).relative_to(root)) for n in names}
        checked_path(root, folder.relative_to(root))
        if {
            p.name for p in folder.iterdir() if p.name != ".DS_Store" and not pending(p)
        } != set(names):
            raise ValueError(f"Unexpected monthly products: {folder}")
        for path in paths:
            if not checked_path(root, path).is_file():
                raise ValueError("Invalid monthly product")
        return paths

    def contract(key, audit):
        phase, h, label = key.split("/")
        i = int(np.searchsorted(months, np.datetime64(label, "M")))
        month = months[i]
        end = (month + 1).astype("datetime64[s]")
        seconds = int((end - month.astype("datetime64[s]")) / np.timedelta64(1, "s"))
        expected = dict(
            phase=phase,
            hemisphere=h,
            index=i,
            month=str(month),
            endpoint=str(end),
            duration_seconds=seconds,
            passed=True,
        )
        if (
            not i
            or str(month) != label
            or phase not in PHASES
            or h not in HEMISPHERES
            or any(audit.get(k) != v for k, v in expected.items())
        ):
            raise ValueError("Wrong monthly audit")

        def check_audit(record):
            limits = {
                "cellwise_closure_K": 3e-13,
                "heat_content_change_relative_error": 1e-8,
                "boundary_import_relative_error": 1e-12,
            }
            if any(not 0 <= record[k] < limit for k, limit in limits.items()):
                raise ValueError("Invalid physical audit residual")
            for name in (
                "independent_source_energies",
                "damping_and_paired_energy_checks",
            ):
                if not record[name] or not all(
                    0
                    <= row["relative_error"]
                    < (1e-12 if name == "independent_source_energies" else 1e-10)
                    for row in record[name].values()
                ):
                    raise ValueError("Invalid energy audit")
            if not all(
                np.isfinite(record[k])
                for k in (
                    "minimum_K",
                    "maximum_K",
                    "area_mean_K",
                    "volume_mean_K",
                    "signed_heat_J",
                    "heat_content_change_J",
                    "actual_import_J",
                    "actual_export_J",
                    "predicted_control_import_J",
                )
            ):
                raise ValueError("Nonfinite monthly audit")

        check_audit(audit)
        deps = set()

        def require(which, index):
            if index:
                path = out / which / h / str(months[index]) / "states.nc"
            elif not depth_case:
                path = out / f"initial_{h}.nc"
            else:
                return
            deps.add(str(path.relative_to(root)))

        require(phase, i - 1)
        if phase == "L0":
            require("L_control", i - 1)
            require("L_control", i)
        proof = "independent_physical_audit.json"
        names = REQUIRED + ([] if depth_case else [proof])
        folder = out / key
        files = members(folder, names)

        def validate(directory, days):
            execution = read(directory / "execution.json")
            if (
                execution["index"] != i
                or execution["month"] != label
                or execution["control"] is not (phase == "L_control")
                or execution["days"] != days
            ):
                raise ValueError("Wrong monthly execution")
            if not depth_case:
                result = read(directory / proof)
                check_audit(result)
                if (
                    result.get("passed") is not True
                    or any(result.get(k) != v for k, v in expected.items())
                    or (days == 0.5 and result != audit)
                ):
                    raise ValueError("Wrong physical proof")

        validate(folder, 0.5)
        verification = set()
        if label in verification_months:
            fine = (
                out / ("refinement" if depth_case else "numerical_verification") / key
            )
            verification = members(fine, names)
            validate(fine, 0.25)
            prefix = f"half_quarter_{phase}_{h}_{i if depth_case else label}"
            for suffix in (".json", "_physical.json"):
                name = str((out / (prefix + suffix)).relative_to(root))
                verification.add(name)
                report = read(checked_path(root, name))
                if suffix == "_physical.json" and [
                    row["time_seconds"] for row in report["rows"]
                ] != list(range(43200, seconds + 1, 43200)):
                    raise ValueError("Incomplete physical refinement")
                if suffix == ".json" and (
                    report["all_passed"] is not True
                    or report["failures"]
                    or {row["time_seconds"] for row in report["rows"]}
                    != set(range(43200, seconds + 1, 43200))
                    or not all(row["passed"] is True for row in report["rows"])
                    or report["hemisphere"] != h
                    or report["left_sha256"] != checksum(folder / "states.nc")
                    or report["right_sha256"] != checksum(fine / "states.nc")
                ):
                    raise ValueError("Wrong refinement proof")
        return files, deps, verification

    return contract


def config(root):
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert (
        cfg["simulation"]["intervals"] == 479 and cfg["simulation"]["endpoints"] == 480
    )
    assert (
        cfg["physics"]["gamma"] == 16.072239642825945
        and cfg["physics"]["kappa"] == 1000
    )
    assert cfg["simulation"]["initial_time"] == "1979-02-01T00:00:00"
    assert cfg["simulation"]["end_time"] == "2019-01-01T00:00:00"
    assert cfg["simulation"]["first_forcing_month"] == "1979-02"
    assert cfg["simulation"]["last_forcing_month"] == "2018-12"
    if cfg["simulation"]["trajectories"] != ["L_control", "L0"]:
        raise ValueError("V04-L requires trajectories L_control then L0")
    assert cfg["physics"]["incoming_subsurface_anomaly"] == "zero"
    assert cfg["physics"]["rho"] == 1025 and cfg["physics"]["cp"] == 3990
    assert cfg["numerics"]["verification_months"] == [
        "1979-02",
        "1980-02",
        "1990-02",
        "2000-02",
        "2008-02",
        "2018-02",
    ]
    assert (
        cfg["numerics"]["coupling_days"] == 0.5
        and cfg["numerics"]["reference_days"] == 0.25
    )
    if cfg["numerics"]["cg_rtol"] != 1e-14 or cfg["numerics"]["cfl"] != 0.25:
        raise ValueError("V04-L requires cg_rtol=1e-14 and cfl=0.25")
    assert [cfg["numerics"][k] for k in ["rms_K", "p99_K", "maximum_K"]] == [
        0.005,
        0.01,
        0.05,
    ]
    return cfg


def provider(root, h):
    cfg = annual_config(root)
    path = (
        root
        / f"runs/scientific_analysis/v03b2_expanded_annual_forcing/coefficients/{h}_runtime.nc"
    )
    from ssta_model.data.annual24 import load_pair

    basis = root / cfg["inputs"][h + "_basis"]
    pc, turbulent, ekman = load_pair(root, h, cfg["inputs"][h + "_basis"], MONTHS)
    return AnnualForcing(
        pc,
        turbulent,
        ekman,
        {
            "representation": "original_annual24_intercept_free",
            "runtime_sha256": checksum(path),
            "basis_sha256": checksum(basis),
            "historical_months": MONTHS.astype(str).tolist(),
            "no_PC_recentering": True,
            "normalization_reference": "Original574months1979-01through2026-10; selected479forcing intervals only",
        },
    )


def case_key(phase, h, index):
    return f"{phase}/{h}/{MONTHS[index]}"


def order():
    return [
        case_key(phase, h, index)
        for index in range(1, 480)
        for h in HEMISPHERES
        for phase in PHASES
    ]


def endpoint_path(root, phase, h, index):
    return (
        root / OUT / f"initial_{h}.nc"
        if index == 0
        else root / OUT / phase / h / str(MONTHS[index]) / "states.nc"
    )


def endpoint(path):
    with xr.open_dataset(path) as d:
        values = d.temperature_anomaly.values
        return values[-1].copy() if values.ndim == 3 else values.copy()


def dependencies(root, phase, h, index):
    paths = [endpoint_path(root, phase, h, index - 1)]
    if phase == "L0":
        paths += [
            endpoint_path(root, "L_control", h, index - 1),
            endpoint_path(root, "L_control", h, index),
        ]
    return {str(p.relative_to(root)): checksum(p) for p in paths}


def audit_case(
    root,
    folder,
    phase,
    h,
    index,
    item,
    forcing,
    previous,
    control_before=None,
    control_after=None,
    days=0.5,
    *,
    months=MONTHS,
    configuration_path=CONFIG,
    frozen=None,
    completed_states=False,
):
    """Independent actual-calendar source/heat/paired/damping/boundary audit."""
    summary = case_summary(folder)
    data = item["data"]
    active = data["active"]
    A = data["area"]
    H = data["H"]
    V = A * H
    month = months[index]
    seconds = float(
        ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
        / np.timedelta64(1, "s")
    )
    duration = seconds / 86400
    execution = read(folder / "execution.json")
    if frozen is None:
        frozen = read(root / OUT / "execution_sources/production/manifest.json")
    if (
        execution["configuration_sha256"] != frozen[configuration_path]
        or execution["days"] != days
    ):
        raise ValueError(f"{folder}: configuration digest or step mismatch")
    if execution["month"] != str(month) or execution["index"] != index:
        raise ValueError(f"{folder}: expected {month} at index {index}")
    if execution["control"] != (phase == "L_control") or execution[
        "geometry_identity"
    ] != geometry_identity(item):
        raise ValueError(f"{folder}: phase or geometry mismatch for {phase}")
    if (
        execution["source_selection"] != item["circulation_selection"]
        or (phase == "L_control" and "prescribed_source_identity" in execution)
        or (
            phase == "L0"
            and execution["prescribed_source_identity"]["enabled"] is not False
        )
    ):
        raise ValueError("Different circulation or donor")
    if execution["forcing_identity"] != forcing.identity:
        raise ValueError(f"{folder}: forcing identity mismatch")
    sources = {
        k: v
        for k, v in frozen.items()
        if k.startswith("src/ssta_model/") and k.endswith(".py")
    }
    if not sources or execution["code_sha256"] != sources:
        raise ValueError("Incomplete or changed execution source inventory")
    count = int(duration / days)
    step = days * 86400
    pattern = (
        [("B", step, 0)]
        if phase == "L_control"
        else [("A", step / 2, 0), ("B", step, 0), ("A", step / 2, step / 2)]
    )
    stages = read(folder / "stages.json")
    assert [
        (
            s["month"],
            s["coupling_index"],
            s["operator"],
            s["dt_seconds"],
            s["physical_offset_seconds"],
        )
        for s in stages
    ] == [
        (str(month), j + 1, kind, dt, j * step + offset)
        for j in range(count)
        for kind, dt, offset in pattern
    ]
    monitor = read(folder / "monitor.json")
    assert [(s["month"], s["operator"], s["dt_seconds"]) for s in monitor] == [
        (s["month"], s["operator"], s["dt_seconds"]) for s in stages
    ]
    assert len(read(folder / "solves.json")) == count
    assert len(read(folder / "advection.json")) == (
        0 if phase == "L_control" else 2 * count
    )

    def coordinates(dataset):
        for axis in ("latitude", "longitude"):
            np.testing.assert_array_equal(dataset[axis], data[axis])

    with xr.open_dataset(folder / "states.nc") as d:
        coordinates(d)
        assert set(d.data_vars) == {"temperature_anomaly"}
        assert (
            d.temperature_anomaly.dims == ("time", "latitude", "longitude")
            and d.temperature_anomaly.units == "K"
        )
        assert (
            d.attrs["accepted"] == 1
            and d.attrs["month"] == str(month)
            and d.attrs["days"] == days
        )
        times = np.arange(count + 1) * step if completed_states else np.array([seconds])
        np.testing.assert_array_equal(d.elapsed_seconds, times)
        np.testing.assert_array_equal(
            d.time, month.astype("datetime64[s]") + times.astype("timedelta64[s]")
        )
        if completed_states:
            saved = d.temperature_anomaly.values
            for state, sample in zip(
                saved[1:], monitor[len(pattern) - 1 :: len(pattern)], strict=True
            ):
                assert (
                    state[active].min() == sample["minimum_K"]
                    and state[active].max() == sample["maximum_K"]
                )
                geometry = item["geometry"]
                reduced = geometry.reduce(state, V[active]) / geometry.mass
                assert (
                    float(np.sum(geometry.mass * reduced**2))
                    == sample["volume_weighted_square_norm_K2_m3"]
                )
            np.testing.assert_array_equal(saved[0], previous)
            assert (
                np.isfinite(saved[:, active]).all()
                and np.isnan(saved[:, ~active]).all()
            )
        assert d.temperature_anomaly.dtype == np.dtype("float64")
        assert d.time.values[-1] == (month + 1).astype("datetime64[ns]")
        final = d.temperature_anomaly.values[-1].copy()
        assert np.isfinite(final[active]).all() and np.isnan(final[~active]).all()
    budget = read(folder / "budget.json")
    assert (
        budget["month"] == str(month)
        and budget["coupling_pieces"] == count
        and budget["coupling_dt_seconds"] == step
    )
    exchange = read(folder / "physical_exchange.json")
    source_errors = {}
    with xr.open_dataset(folder / "tendencies.nc") as d:
        assert d.attrs["interval_start"] == str(month.astype("datetime64[s]"))
        assert d.attrs["interval_end"] == str((month + 1).astype("datetime64[s]"))
        components = [*PROCESSES, "numerical_residual"] + (
            [] if phase == "L_control" else [SOURCE_NAME]
        )
        coordinates(d)
        assert set(d.data_vars) == set(components) | {
            "net_tendency",
            "native_cap_projection",
        }
        for field in d.data_vars.values():
            assert (
                field.dims == ("latitude", "longitude")
                and field.units == "K/day"
                and field.dtype == np.float64
            )
            assert np.isfinite(field.values[active]).all()
        np.testing.assert_array_equal(
            d.net_tendency.values[active], ((final - previous) / duration)[active]
        )
        closure = float(
            abs(
                final - previous - duration * sum(d[name].values for name in components)
            )[active].max()
        )
        assert closure < 3e-13
        for field, name, ledger in zip(
            forcing(index),
            ["atmospheric_heating", "ekman_heating"],
            ["atmospheric_forcing_J", "ekman_mean_gradient_J"],
        ):
            expected = shared_polar_tendency(
                field * 86400 / (RHO_CP * H), A, H, data["latitude"]
            )
            np.testing.assert_allclose(
                d[name].values[active], expected[active], rtol=2e-12, atol=3e-14
            )
            energy = float(seconds * np.sum(field[active] * A[active]))
            scale = float(seconds * np.sum(abs(field[active]) * A[active]))
            error = abs(energy - budget[ledger]) / max(scale, 1.0)
            assert error < 1e-12
            source_errors[ledger] = {"independent_J": energy, "relative_error": error}
        energy_errors = {}
        for field, ledger in [
            ("surface_damping", "air_sea_damping_J"),
            ("vertical_exchange", "obduction_damping_J"),
        ]:
            increment = d[field].values[active] * duration
            energy = float(RHO_CP * np.sum(V[active] * increment))
            scale = float(RHO_CP * np.sum(V[active] * abs(increment)))
            error = abs(energy - budget[ledger]) / max(scale, 1.0)
            assert error < 1e-10
            energy_errors[ledger] = {"independent_J": energy, "relative_error": error}
        if phase == "L0":
            assert not np.any(d[SOURCE_NAME].values[active])
    heat_change = float(RHO_CP * np.sum(V[active] * (final - previous)[active]))
    heat_scale = float(RHO_CP * np.sum(V[active] * abs(final - previous)[active]))
    heat_error = abs(heat_change - budget["heat_content_change_J"]) / max(
        heat_scale, 1.0
    )
    assert heat_error < 1e-8
    boundary_error = 0.0
    predicted = 0.0
    if phase == "L0":
        grid = item["grid"]
        left, right = grid.native_left[grid.open], grid.native_right[grid.open]
        inflow = grid.outward < 0
        before = 0.5 * (control_before.ravel()[left] + control_before.ravel()[right])
        after = 0.5 * (control_after.ravel()[left] + control_after.ravel()[right])
        predicted = float(
            RHO_CP
            * seconds
            * np.sum(-grid.outward[inflow] * 0.5 * (before[inflow] + after[inflow]))
        )
        scale = float(
            RHO_CP
            * seconds
            * np.sum(
                abs(grid.outward[inflow])
                * 0.5
                * (abs(before[inflow]) + abs(after[inflow]))
            )
        )
        boundary_error = abs(predicted - exchange["import_J"]) / max(scale, 1.0)
        assert boundary_error < 1e-12
    else:
        assert (
            exchange["import_J"] == 0
            and exchange["export_J"] == 0
            and budget["obduction_damping_J"] == 0
        )
    return {
        "passed": True,
        "index": index,
        "month": str(month),
        "endpoint": str((month + 1).astype("datetime64[s]")),
        "phase": phase,
        "hemisphere": h,
        "duration_seconds": seconds,
        "cellwise_closure_K": closure,
        "independent_source_energies": source_errors,
        "damping_and_paired_energy_checks": energy_errors,
        "heat_content_change_J": heat_change,
        "heat_content_change_relative_error": heat_error,
        "predicted_control_import_J": predicted,
        "actual_import_J": exchange["import_J"],
        "actual_export_J": exchange["export_J"],
        "boundary_import_relative_error": boundary_error,
        "physical_guard_summary": {
            k: summary[k]
            for k in [
                "maximum_physical_W_m2",
                "maximum_physical_relative",
                "maximum_stage_relative",
                "maximum_advection_relative",
                "maximum_CFL",
            ]
        },
        "minimum_K": float(final[active].min()),
        "maximum_K": float(final[active].max()),
        "area_mean_K": float(np.average(final[active], weights=A[active])),
        "volume_mean_K": float(np.average(final[active], weights=V[active])),
        "signed_heat_J": float(RHO_CP * np.sum(V[active] * final[active])),
    }


def retain_json(path, value):
    if path.exists():
        if read(path) != value:
            raise ValueError(f"Retained evidence mismatch: {path}")
    else:
        atomic_json(path, value)


def make_runner(root, context, item, h, phase, forcing, days):
    runtime_parameters = configuration(root)[1]
    assert runtime_parameters["gamma_w_m2_k"] == 16.072239642825945
    assert runtime_parameters["kappa_m2_s"] == 1000.0
    runner = MonthlyRunner(
        root,
        context,
        item,
        h,
        control=phase == "L_control",
        days=days,
        configuration_path=CONFIG,
        forcing_provider=forcing,
        months=MONTHS,
        prescribed_source_provider=None
        if phase == "L_control"
        else SubsurfaceSource(root, h, item, False),
    )
    assert (
        runner.s.gamma == 16.072239642825945
        and runner.s.rho_cp == RHO_CP
        and runner.s.rtol == 1e-14
        and runner.s.method == "crank_nicolson"
    )
    return runner


def status(root):
    out = root / OUT
    markers = list((out / "committed").rglob("*.json"))
    try:
        with exclusive_writer(out):
            active = False
    except RuntimeError:
        active = True
    progress = read(out / "progress.json") if (out / "progress.json").exists() else None
    return {
        "active_writer": active,
        "accepted_hemisphere_month_cases": len(markers),
        "required_cases": 1916,
        "production_complete": (out / "production_complete.json").exists(),
        "progress": progress,
    }


def _verify_initial(initial, active):
    if not np.all(endpoint(initial)[active] == 0):
        raise ValueError(f"{initial}: expected zero initial anomaly on active cells")


def production(root, resume=False):
    cfg = config(root)
    out = root / OUT
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Declared single-thread numerical policy required")
    with exclusive_writer(out) as owner:
        already_complete = (out / "production_complete.json").exists()
        if (
            (out / "production_started.json").exists()
            and not resume
            and not already_complete
        ):
            raise RuntimeError(
                "Inspect status/receipts and explicitly resume; never start a second historical pair"
            )
        frozen = read(out / "execution_sources/production/manifest.json")
        verify_files(root, frozen)
        if not read(out / "implementation_acceptance.json")["passed"]:
            raise ValueError("V04-L implementation acceptance failed")
        sources = read(out / "source_identity_preflight.json")
        for h in HEMISPHERES:
            assert (
                checksum(root / sources[h]["basis_path"]) == sources[h]["basis_sha256"]
            )
            assert (
                checksum(root / sources[h]["coefficient_path"])
                == sources[h]["coefficient_sha256"]
            )
        runtime_parameters = configuration(root)[1]
        assert runtime_parameters["ekman_forcing"] == "mean"
        assert runtime_parameters["advection"] and runtime_parameters["obduction"]
        assert runtime_parameters["obduction_scheme"] == "paired"
        assert (
            runtime_parameters["gamma_w_m2_k"] == cfg["physics"]["gamma"]
            and runtime_parameters["kappa_m2_s"] == cfg["physics"]["kappa"]
        )
        expected_code = {p: d for p, d in frozen.items() if p in code_records(root)}
        assert already_complete or code_records(root) == expected_code, (
            "Production package set changed; preserve and inspect frozen source before resume"
        )
        identity = {
            "configuration_sha256": checksum(root / CONFIG),
            "production_archive_manifest_sha256": checksum(
                out / "execution_sources/production/manifest.json"
            ),
            "source_identity_preflight_sha256": checksum(
                out / "source_identity_preflight.json"
            ),
        }
        history = AcceptedHistory(
            root,
            out,
            identity,
            order(),
            monthly_contract(root, out, MONTHS, cfg["numerics"]["verification_months"]),
        )
        accepted = history.verified_prefix()
        if already_complete:
            if accepted != 1916:
                raise ValueError(f"V04-L completion has only {accepted} verified cases")
            return read(out / "production_complete.json")
        context, items = setup(root)
        for key in order()[:accepted]:
            _, h, _ = key.split("/")
            items[h]["grid"].require_compatible(read(out / key / "execution.json"))
        forcing = {h: provider(root, h) for h in HEMISPHERES}
        for h, item in items.items():
            initial = out / f"initial_{h}.nc"
            if not initial.exists():
                assert accepted == 0
                zero = np.where(item["data"]["active"], 0.0, np.nan)
                write_dataset(
                    xr.Dataset(
                        {"temperature_anomaly": (("latitude", "longitude"), zero)},
                        coords={
                            "latitude": item["data"]["latitude"],
                            "longitude": item["data"]["longitude"],
                        },
                        attrs={
                            "time": "1979-02-01T00:00:00",
                            "units": "K",
                            "shared_zero_initial_state_for": "L_control and L0",
                        },
                    ),
                    initial,
                )
            _verify_initial(initial, item["data"]["active"])
        invocation = (
            datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            + "_"
            + str(os.getpid())
            + "_"
            + uuid.uuid4().hex[:8]
        )
        invocation_root = out / "executions" / invocation
        invocation_root.mkdir(parents=True)
        atomic_json(
            invocation_root / "started.json",
            {
                **owner,
                "identity": identity,
                "resumed": resume,
                "verified_accepted_cases_before_start": accepted,
                "time_UTC": datetime.now(timezone.utc).isoformat(),
            },
        )
        if not (out / "production_started.json").exists():
            atomic_json(
                out / "production_started.json",
                {
                    "identity": identity,
                    "one_pair_only": True,
                    "first_invocation": invocation,
                    "zero_initial_time": "1979-02-01",
                    "intervals": 479,
                },
            )
        runners = {
            (phase, h): make_runner(root, context, items[h], h, phase, forcing[h], 0.5)
            for h in HEMISPHERES
            for phase in PHASES
        }
        started = perf_counter()
        checks = {}
        for position, key in enumerate(order()):
            if position < accepted:
                continue
            phase, h, month = key.split("/")
            index = int(np.searchsorted(MONTHS, np.datetime64(month, "M")))
            item = items[h]
            remaining = len(order()) - position
            resource = read(out / "resource_preflight.json")
            required_free = (
                resource["reserved_system_and_other_activity_headroom_bytes"]
                + resource["temporary_recovery_working_bytes"]
                + resource["compact_analysis_figures_difference_fields_bytes"]
                + resource["metadata_receipts_source_archives_bytes"]
                + int(
                    np.ceil(
                        resource["retained_trajectory_and_numerical_budget_bytes"]
                        * remaining
                        / 1916
                    )
                )
            )
            if shutil.disk_usage(root).free < required_free:
                raise RuntimeError(
                    "Resource gate failed during production; accepted history is preserved for resume"
                )
            dep = dependencies(root, phase, h, index)
            previous = endpoint(endpoint_path(root, phase, h, index - 1))
            cb = (
                endpoint(endpoint_path(root, "L_control", h, index - 1))
                if phase == "L0"
                else None
            )
            ca = (
                endpoint(endpoint_path(root, "L_control", h, index))
                if phase == "L0"
                else None
            )
            folder = out / phase / h / month
            checkmonth = month in cfg["numerics"]["verification_months"]

            def compute(destination):
                runners[phase, h].month(
                    index, previous, cb, ca, destination, completed_states=checkmonth
                )

            def validate(destination):
                item["grid"].require_compatible(read(destination / "execution.json"))
                return audit_case(
                    root,
                    destination,
                    phase,
                    h,
                    index,
                    item,
                    forcing[h],
                    previous,
                    cb,
                    ca,
                    completed_states=checkmonth,
                )

            audit, recovery_mode = recover_or_compute(
                root,
                folder,
                REQUIRED,
                out / "incomplete_evidence" / invocation,
                compute,
                validate,
            )
            proof = folder / "independent_physical_audit.json"
            if proof.exists():
                if read(proof) != audit:
                    raise ValueError(f"Independent physical audit mismatch: {proof}")
            else:
                atomic_json(proof, audit)
            verification_files = {}
            if checkmonth:
                reference = out / "numerical_verification" / phase / h / month

                def compute_reference(destination):
                    quarter = make_runner(
                        root, context, item, h, phase, forcing[h], 0.25
                    )
                    quarter.month(
                        index, previous, cb, ca, destination, completed_states=True
                    )

                def validate_reference(destination):
                    item["grid"].require_compatible(
                        read(destination / "execution.json")
                    )
                    return audit_case(
                        root,
                        destination,
                        phase,
                        h,
                        index,
                        item,
                        forcing[h],
                        previous,
                        cb,
                        ca,
                        days=0.25,
                        completed_states=True,
                    )

                reference_audit, _ = recover_or_compute(
                    root,
                    reference,
                    REQUIRED,
                    out / "incomplete_numerical_evidence" / invocation,
                    compute_reference,
                    validate_reference,
                )
                if not (reference / "independent_physical_audit.json").exists():
                    atomic_json(
                        reference / "independent_physical_audit.json", reference_audit
                    )
                else:
                    assert (
                        read(reference / "independent_physical_audit.json")
                        == reference_audit
                    )
                report_name = f"half_quarter_{phase}_{h}_{month}"
                report = comparison(
                    root, item, h, folder, reference, report_name, destination=OUT
                )
                assert report["left_sha256"] == checksum(folder / "states.nc")
                assert report["right_sha256"] == checksum(reference / "states.nc")
                if not report["all_passed"]:
                    blocker = out / f"numerical_blocker_{phase}_{h}_{month}.json"
                    if not blocker.exists():
                        atomic_json(
                            blocker,
                            {"result": report, "original_thresholds_unchanged": True},
                        )
                    raise RuntimeError(
                        "Original numerical refinement gate failed: " + key
                    )
                verification_files = file_records(root, reference)
                for name in [report_name + ".json", report_name + "_physical.json"]:
                    verification_files[str((out / name).relative_to(root))] = checksum(
                        out / name
                    )
                checks[key] = report
            history.accept(
                position, file_records(root, folder), dep, verification_files, audit
            )
            progress = {
                "accepted_cases": position + 1,
                "required_cases": 1916,
                "last_key": key,
                "last_endpoint": audit["endpoint"],
                "case_mode": recovery_mode,
                "current_invocation": invocation,
                "pid": owner["pid"],
                "hostname": socket.gethostname(),
                "free_bytes": shutil.disk_usage(root).free,
                "time_UTC": datetime.now(timezone.utc).isoformat(),
                "minimum_K": audit["minimum_K"],
                "maximum_K": audit["maximum_K"],
                "signed_heat_J": audit["signed_heat_J"],
            }
            temp = out / (".progress_" + invocation + ".json")
            with temp.open("w") as stream:
                json.dump(progress, stream, indent=2)
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temp, out / "progress.json")
            with (out / "progress_history.jsonl").open("a") as stream:
                stream.write(json.dumps(progress) + "\n")
                stream.flush()
                os.fsync(stream.fileno())
            if phase == "L0":
                print(
                    "L accepted",
                    h,
                    index,
                    month,
                    "cases",
                    position + 1,
                    "/1916",
                    flush=True,
                )
        if history.verified_prefix() != 1916:
            raise ValueError("V04-L requires 1916 accepted cases before completion")
        reports = {}
        for month in cfg["numerics"]["verification_months"]:
            for h in HEMISPHERES:
                for phase in PHASES:
                    name = f"half_quarter_{phase}_{h}_{month}"
                    record = read(out / (name + ".json"))
                    if not record["all_passed"]:
                        raise ValueError(f"V04-L numerical verification failed: {name}")
                    reports[name] = record
        retain_json(
            out / "numerical_acceptance.json",
            {
                "all_passed": True,
                "checks": reports,
                "checks_count": 24,
                "no_threshold_changes": True,
            },
        )
        atomic_json(
            invocation_root / "completed.json",
            {
                "seconds": perf_counter() - started,
                "accepted_cases_added": 1916 - accepted,
            },
        )
        atomic_json(
            out / "production_complete.json",
            {
                "complete": True,
                "full_trajectory": "L0",
                "fresh_matched_control": "L_control",
                "intervals": 479,
                "endpoints_per_trajectory": 480,
                "accepted_cases": 1916,
                "numerical_checks": 24,
                "final_time": "2019-01-01",
                "final_invocation_seconds": perf_counter() - started,
                "invocations": [
                    str(p.relative_to(out))
                    for p in sorted((out / "executions").glob("*/started.json"))
                ],
            },
        )
        return read(out / "production_complete.json")
