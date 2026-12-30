"""Independent calendar, physical closure and accepted-product contracts."""

import json
from math import isfinite

import numpy as np
import xarray as xr

from ssta_model.accepted_history import checked_path, pending
from ssta_model.analysis.forcing_characterization import shared_polar_tendency
from ssta_model.file_identity import digest as checksum
from ssta_model.monthly import PROCESSES, RHO_CP, geometry_identity


def read(path):
    return json.loads(path.read_bytes())


SOURCE_NAME = "incoming_subsurface_heating"


def reporting_rows(monitors, solves, reporting, days, control):
    """Check exact null pattern: only expensive observations may be absent."""
    if reporting not in ("daily", "full"):
        raise ValueError("Unknown reporting policy")
    stride = 1 if reporting == "full" else round(1 / days)
    stages = 1 if reporting == "full" or control else 3
    keys = (
        "gradient_rms_K_100km",
        "neighbour_contrast_rms_K",
        "neighbour_contrast_maximum_K",
        "high_mode_projection_K",
    )
    for rows, step, fields in (
        (monitors, stride * stages, keys),
        (solves, stride, ("physical_p95_W_m2", "physical_p99_W_m2")),
    ):
        for i, row in enumerate(rows, 1):
            for key in fields:
                if (
                    row[key] is not None
                    if i % step
                    else row[key] is None or not isfinite(row[key])
                ):
                    raise ValueError("Incorrect diagnostic coverage")
    return monitors[stride * stages - 1 :: stride * stages]


def case_summary(folder, *, reporting=None, days=None, control=None, evaluation=None):
    def checked(value, field, limit):
        if (
            evaluation is not None
            and isfinite(value)
            and value > limit
            and field
            in {
                "physical_maximum_W_m2",
                "physical_norm_relative_residual",
                "relative_budget_residual",
                "whole_step_relative_budget",
                "maximum_cell_closure_tolerance_ratio",
            }
        ):
            evaluation.breaches.append((field, value, limit))
            return value
        if not isfinite(value) or value > limit:
            raise ValueError(
                f"{folder}: {field}={value!r} must be finite and <= {limit}"
            )
        return value

    def maximum(rows, field, limit, *, default=None):
        values = (checked(row[field], field, limit) for row in rows)
        return max(values) if default is None else max(values, default=default)

    p = read(folder / "performance.json")
    b = read(folder / "budget.json")
    s = read(folder / "solves.json")
    st = read(folder / "stages.json")
    a = read(folder / "advection.json")
    m = read(folder / "monitor.json")
    detail = m if reporting is None else reporting_rows(m, s, reporting, days, control)
    for i, solve in enumerate(s):
        if evaluation is not None:
            evaluation.check(solve, i)
        elif solve["rejected"] or solve["cg_status"] != 0:
            raise ValueError(
                f"{folder}: rejected step or failed cg_status at solve {i}"
            )
    cfl_limit = getattr(evaluation, "experimental_cfl", 0.25)
    if not 0 < cfl_limit <= 0.5:
        raise ValueError("Invalid evaluation CFL")
    r = {
        "path": str(folder),
        "performance": p,
        "budget": b,
        "maximum_physical_W_m2": maximum(s, "physical_maximum_W_m2", 1e-6),
        "maximum_physical_relative": maximum(
            s, "physical_norm_relative_residual", 1e-10
        ),
        "maximum_stage_relative": maximum(st, "relative_budget_residual", 1e-10),
        "maximum_advection_relative": maximum(
            a, "relative_budget_residual", 1e-10, default=0.0
        ),
        "maximum_CFL": maximum(
            a, "max_absolute_face_CFL", cfl_limit + 1e-12, default=0.0
        ),
        "minimum_K": min(x["minimum_K"] for x in m),
        "maximum_K": max(x["maximum_K"] for x in m),
        "maximum_neighbour_contrast_K": max(
            x["neighbour_contrast_maximum_K"] for x in detail
        ),
        "maximum_gradient_K_100km": max(x["gradient_rms_K_100km"] for x in detail),
        "maximum_high_mode_K": max(abs(x["high_mode_projection_K"]) for x in detail),
    }
    checked(b["whole_step_relative_budget"], "whole_step_relative_budget", 1e-8)
    checked(
        p["maximum_cell_closure_tolerance_ratio"],
        "maximum_cell_closure_tolerance_ratio",
        1,
    )
    for stage in st:
        if (
            stage["operator"] == "B"
            and stage["temperature_quadrature"] != "reduced old/new average"
        ):
            raise ValueError(f"{folder}: invalid B temperature_quadrature")
    return r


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


def endpoint(path):
    with xr.open_dataset(path) as d:
        values = d.temperature_anomaly.values
        return values[-1].copy() if values.ndim == 3 else values.copy()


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
    months,
    configuration_path,
    frozen,
    code=None,
    completed_states=False,
    reporting=None,
    evaluation=None,
):
    """Independent actual-calendar source/heat/paired/damping/boundary audit."""
    summary = case_summary(
        folder,
        reporting=reporting,
        days=days,
        control=phase == "L_control",
        evaluation=evaluation,
    )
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
    sources = (
        code
        if code is not None
        else {
            k: v
            for k, v in frozen.items()
            if k.startswith("src/ssta_model/") and k.endswith(".py")
        }
    )
    if not sources or execution["code_sha256"] != sources:
        raise ValueError("Incomplete or changed execution source inventory")
    count = int(duration / days)
    step = days * 86400
    if evaluation is not None:
        count = int(np.ceil(seconds / step))
        step = seconds / count
    pattern = (
        [("B", step, 0)]
        if phase == "L_control"
        else [("A", step / 2, 0), ("B", step, 0), ("A", step / 2, step / 2)]
    )
    split = getattr(evaluation, "experimental_split", None)
    if split:
        if step != 86400 or execution.get("experimental_split") != split:
            raise ValueError("Wrong experimental composition")
        widths = {"BAB": (0, 24, 0), "Q4": (4, 16, 4), "Q6": (6, 12, 6)}[split]
        left, middle, right = (n * 3600 for n in widths)
        pattern = [
            (op, dt, t)
            for op, dt, t in [
                ("A", left, 0),
                ("B", 43200, 0),
                ("A", middle, left),
                ("B", 43200, 43200),
                ("A", right, left + middle),
            ]
            if dt and (phase != "L_control" or op == "B")
        ]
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
    assert len(read(folder / "solves.json")) == count * sum(
        op == "B" for op, _, _ in pattern
    )
    assert len(read(folder / "advection.json")) == count * sum(
        op == "A" for op, _, _ in pattern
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
            d.attrs["accepted"] == int(evaluation is None)
            and d.attrs.get("experimental", 0) == int(evaluation is not None)
            and (
                evaluation is None
                or d.attrs.get("acceptance") == "not a production history"
            )
            and d.attrs["month"] == str(month)
            and d.attrs["days"] == days
        )
        times = np.arange(count + 1) * step if completed_states else np.array([seconds])
        if evaluation is not None and completed_states:
            # Writer accumulates intervals, then rounds calendar labels to seconds.
            times = np.cumsum(np.r_[0.0, np.full(count, step)])
        np.testing.assert_array_equal(d.elapsed_seconds, times)
        np.testing.assert_array_equal(
            d.time,
            month.astype("datetime64[s]") + np.rint(times).astype("timedelta64[s]"),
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
        "passed": evaluation is None,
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
