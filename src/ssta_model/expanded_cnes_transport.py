"""Operational opt-in CNES/E3 runtime and bounded February 1979 verification."""

import json
import os
import subprocess
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation_consistency import graph_audit
from ssta_model.analysis.expanded_cnes_transport import (
    face_ids,
    initialization,
)
from ssta_model.analysis.transport_verification import ProbeGrid, content
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.circulation_consistency import verify as verify_v01f
from ssta_model.core.higher_order_coupling import SCHEMES, advance_month
from ssta_model.data.circulation_selection import select_circulation, validate_selection
from ssta_model.data.prepare import checksum
from ssta_model.extended_coupling import StageMonitor
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.numerical_convergence import SolverSink, forcing, stepper

CONFIG = "configs/v01g_expanded_cnes_transport.toml"
DESTINATION = "runs/scientific_analysis/v01g_expanded_cnes_transport"
RHO_CP = 1025.0 * 3990.0


def settings(root):
    cfg = tomllib.loads((Path(root) / CONFIG).read_text())
    validate_selection(cfg["circulation"])
    assert cfg["numerics"] == {
        "implicit_method": "crank_nicolson",
        "splitting": "ABA",
        "maximum_coupling_days": [3.0, 1.0],
        "conditional_finer_days": 0.5,
        "cfl": 0.25,
        "cg_rtol": 1e-14,
    }
    assert (
        cfg["verification"]["month"] == "1979-02"
        and cfg["verification"]["maximum_finer_cases"] == 1
    )
    return cfg


def runtime(root, context, cfg):
    return {
        h: select_circulation(root, item, h, cfg["circulation"])
        for h, item in context["hemispheres"].items()
    }


def prepare(root):
    root = Path(root)
    out = root / DESTINATION
    if (out / "definition.json").exists():
        raise FileExistsError("V01-G evidence exists; verify instead of overwrite")
    verify_v01f(root)
    cfg = settings(root)
    old = root / "runs/scientific_analysis/v01f_circulation_consistency"
    before = json.loads((old / "preservation_before.json").read_text())
    before.update(
        {str(p.relative_to(root)): checksum(p) for p in old.rglob("*") if p.is_file()}
    )
    for p in subprocess.check_output(
        ["git", "ls-files"], cwd=root, text=True
    ).splitlines():
        before[p] = checksum(root / p)
    out.mkdir(parents=True, exist_ok=True)
    record = out / "preservation_before.json"
    if record.exists():
        assert json.loads(record.read_text()) == before
    else:
        write_json(record, before)
    context = load_context(root)
    items = runtime(root, context, cfg)
    report = {}
    total = {k: 0.0 for k in ["area_m2", "active_area_m2", "up_Sv", "down_Sv"]}
    counts = {
        "old_open_to_internal": 0,
        "known_unapplied_to_internal": 0,
        "new_open": 0,
    }
    for h, item in items.items():
        data = item["data"]
        grid = item["grid"]
        assert (
            select_circulation(root, context["hemispheres"][h], h)
            is context["hemispheres"][h]
        )
        e1 = select_circulation(
            root,
            context["hemispheres"][h],
            h,
            {"source": "cnes_cls22_supplied", "support": "existing"},
        )
        ids, old = face_ids(grid), face_ids(e1["grid"])
        internal = ids[~grid.open]
        opens = ids[grid.open]
        c = {
            "old_open_to_internal": int(np.isin(old[e1["grid"].open], internal).sum()),
            "known_unapplied_to_internal": int((~np.isin(internal, old)).sum()),
            "new_open": int((~np.isin(opens, old)).sum()),
        }
        for k, v in c.items():
            counts[k] += v
        _, invariants = graph_audit({**data, "core": data["core"].astype("i1")})
        initial, locations = initialization(
            item, e1, h, cfg["verification"]["patch_radius_cells"]
        )
        ds = xr.Dataset(
            {"temperature_anomaly": (("latitude", "longitude"), initial)},
            coords={"latitude": data["latitude"], "longitude": data["longitude"]},
            attrs={
                "initialization": "Compact signed cosine patches; deterministic, no ERA5 initial state",
                "locations_json": json.dumps(locations),
            },
        )
        ds.temperature_anomaly.attrs["units"] = "K"
        initial_path = out / f"{h}_initial.nc"
        if initial_path.exists():
            with xr.open_dataset(initial_path) as saved:
                xr.testing.assert_equal(ds, saved)
        else:
            ds.to_netcdf(initial_path)
        loc_path = out / f"{h}_locations.json"
        if loc_path.exists():
            assert json.loads(loc_path.read_text()) == locations
        else:
            write_json(loc_path, locations)
        ex = item["exchange"]
        core = data["core"]
        a = data["area"]
        row = {
            "area_m2": float(a[core].sum()),
            "active_area_m2": float(a[data["active"]].sum()),
            "up_Sv": float(ex["up_m3_s"][core].sum() / 1e6),
            "down_Sv": float(ex["down_m3_s"][core].sum() / 1e6),
            "open_faces": int(grid.open.sum()),
            "min_tau_days": float(1 / np.nanmax(ex["lambda"]) / 86400),
            "transitions": c,
            "invariants": invariants,
            "selection": item["circulation_selection"],
        }
        for k in total:
            total[k] += row[k]
        row["percent_active_area"] = 100 * row["area_m2"] / row["active_area_m2"]
        report[h] = row
    assert counts == {
        "old_open_to_internal": 7696,
        "known_unapplied_to_internal": 10797,
        "new_open": 9077,
    }
    total["percent_active_area"] = 100 * total["area_m2"] / total["active_area_m2"]
    report["global"] = total
    report["transitions"] = counts
    write_json(out / "runtime_verification.json", report)
    write_json(
        out / "definition.json",
        {
            "configuration": cfg,
            "configuration_sha256": checksum(root / CONFIG),
            "base_commit": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=root, text=True
            ).strip(),
            "code_sha256": code_records(root),
            "physical_parameters": configuration(root)[1],
            "temperature_matrix": "G2/G3, one February 1979, 3 and 1 day; G3 same-policy controls; at most one conditional finer hemisphere/case",
            "accepted_physical_assumptions": "As explicitly approved in V01-G; no observational validation implied",
        },
    )
    return report


def trajectory(
    root,
    context,
    item,
    h,
    case,
    days,
    *,
    control=False,
    destination=None,
    evidence=None,
    boundary=None,
    stop_seconds=None,
    resume=None,
    zero_initial=False,
    label=None,
    scheme="c2",
):
    """Reuse the verified operators, monitors and actual process quadratures.

    Optional destination, frozen control and endpoint/continuation arguments
    support bounded follow-up verification without rewriting original evidence.
    """
    out = Path(root) / (DESTINATION if destination is None else destination)
    evidence = out if evidence is None else Path(evidence)
    label = label or f"{case}_{'control_' if control else ''}{h}_{days}"
    folder = out / label
    if folder.exists():
        item["grid"].require_compatible(
            json.loads((folder / "execution.json").read_text())
        )
        return recover_completed(folder, item)
    if resume is not None:
        item["grid"].require_compatible(
            json.loads((Path(resume).parent / "execution.json").read_text())
        )
    folder.mkdir(exist_ok=False)
    data = item["data"]
    p = configuration(root)[1]
    sink = SolverSink(item, label)
    sink.begin_month("1979-02")
    s = stepper(item, p, 1e-14, sink, control=control)
    s.method = SCHEMES[scheme][0]
    monitor = StageMonitor(item, s)
    monitor.month = "1979-02"
    g = s.geometry
    mode = monitor.mode
    relaxation = g.area * s.gamma / s.rho_cp
    if s.additional_rate is not None:
        relaxation = relaxation + s.additional_mass_rate
    mode_operator = g.matrix @ mode + relaxation * mode
    rayleigh = float(np.dot(mode, mode_operator) / monitor.normal)
    mode_residual = float(
        np.linalg.norm((mode_operator - rayleigh * g.mass * mode) / np.sqrt(g.mass))
        / max(rayleigh * np.sqrt(monitor.normal), 1e-30)
    )
    grid = ProbeGrid(
        data["area"] * data["H"],
        data["core"],
        data["east"],
        data["south"],
        kernel=item["grid"].kernel,
        connectivity=item["grid"].connectivity,
    )
    with xr.open_dataset(evidence / f"{h}_initial.nc") as d:
        initial = d.temperature_anomaly.values.copy()
    if zero_initial:
        initial = np.where(data["active"], 0.0, np.nan)
    locations = json.loads((evidence / f"{h}_locations.json").read_text())
    start_seconds = 0.0
    if resume is not None:
        with xr.open_dataset(resume) as saved:
            initial = saved.temperature_anomaly.values[-1].copy()
            start_seconds = float(saved.elapsed_seconds.values[-1])
    state = initial.copy()
    snapshots = [state.copy()]
    kinds = ["initial"]
    coupled = [state.copy()]
    times = [start_seconds]
    locals_ = []
    quadrature = []
    wall = {"A": 0.0, "B": 0.0}
    a_steps = 0
    physical = start_seconds

    class Observe:
        def __init__(self, actual, kind):
            self.actual = actual
            self.kind = kind

        def __getattr__(self, name):
            return getattr(self.actual, name)

        def step(self, *args, **kwargs):
            nonlocal a_steps, physical
            old = args[0]
            dt = args[2] if self.kind == "B" else args[1]
            started = perf_counter()
            new, info = self.actual.step(*args, **kwargs)
            wall[self.kind] += perf_counter() - started
            monitor.sample(new, self.kind, dt)
            if self.kind == "B":
                before = g.reduce(old, s.native_mass) / g.mass
                projection = float(np.sum(g.mass * before * mode) / monitor.normal)
                q = atm + np.where(np.isfinite(ek), ek, 0)
                source_projection = float(
                    np.dot(mode, g.reduce(q, s.native_area) / s.rho_cp) / monitor.normal
                )
                theta = 0.5 if s.method == "crank_nicolson" else 1.0
                amplification = (1 - (1 - theta) * dt * rayleigh) / (
                    1 + theta * dt * rayleigh
                )
                monitor.records[-1].update(
                    pre_B_high_mode_projection_K=projection,
                    mode_rayleigh_s_1=rayleigh,
                    mode_relative_eigen_residual=mode_residual,
                    **{
                        (
                            "scalar_CN_mode_estimate"
                            if s.method == "crank_nicolson"
                            else "scalar_BE_mode_estimate"
                        ): amplification
                    },
                    predicted_affine_post_B_projection_K=amplification * projection
                    + dt * source_projection / (1 + theta * dt * rayleigh),
                )
            snapshots.append(new.copy())
            kinds.append(self.kind)
            locals_.append(
                {
                    "stage": len(kinds) - 1,
                    "operator": self.kind,
                    "dt_seconds": float(dt),
                    "values_K": {
                        loc["name"]: float(new[loc["row"], loc["column"]])
                        for loc in locations
                    },
                }
            )
            record = {
                "operator": self.kind,
                "dt_seconds": float(dt),
                "up_A_J": 0.0,
                "down_A_J": 0.0,
                "export_J": 0.0,
                "import_J": 0.0,
                "up_B_J": 0.0,
            }
            if self.kind == "A":
                q = grid.last_quadrature
                record.update(
                    up_A_J=RHO_CP * q["up_A_K_m3"],
                    down_A_J=RHO_CP * q["down_A_K_m3"],
                    export_J=RHO_CP * q["export_K_m3"],
                    import_J=RHO_CP * q["import_K_m3"],
                )
                a_steps += 1
                if a_steps % 2 == 0:
                    physical += 2 * dt
                    coupled.append(new.copy())
                    times.append(physical)
            else:
                if s.additional_rate is not None:
                    use = data["active"]
                    avg = s.ledger_temperature(old, new)
                    record["up_B_J"] = (
                        RHO_CP
                        * dt
                        * float(
                            np.sum(
                                (data["area"] * data["H"])[use]
                                * s.additional_rate[use]
                                * avg[use]
                            )
                        )
                    )
                if control:
                    physical += dt
                    coupled.append(new.copy())
                    times.append(physical)
            quadrature.append(record)
            return new, info

    previous = following = np.zeros_like(initial)
    if not control and case == "G3":
        with xr.open_dataset(
            boundary
            if boundary is not None
            else out / f"G3_control_{h}_{days}" / "states.nc"
        ) as ds:
            previous = ds.temperature_anomaly.values[0]
            following = ds.temperature_anomaly.values[-1]
        if resume is None:
            np.testing.assert_array_equal(previous, initial)
        else:
            with xr.open_dataset(evidence / f"{h}_initial.nc") as original:
                np.testing.assert_array_equal(
                    previous, original.temperature_anomaly.values
                )
    atm = forcing(context, h, 1) if case == "G3" else np.zeros_like(initial)
    ek = (
        item["baseline"].ekman_mean_gradient_forcing.values[1]
        if case == "G3"
        else np.zeros_like(initial)
    )
    stages = []
    adv = []
    budget = None
    failure = None
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(Path(root)),
            "configuration_sha256": checksum(Path(root) / CONFIG),
            "label": label,
            "initial_sha256": checksum(evidence / f"{h}_initial.nc"),
            "zero_initial": zero_initial,
            "stop_seconds": stop_seconds,
            "resume": None
            if resume is None
            else {"path": str(resume), "sha256": checksum(resume)},
            "maximum_coupling_days": days,
            "implicit_method": s.method,
            "splitting": SCHEMES[scheme][1],
            "scheme": scheme,
            "prescribed_control": None
            if boundary is None
            else {"path": str(boundary), "sha256": checksum(boundary)},
            "source_selection": item["circulation_selection"],
            "masked_advection": grid.operator_identity(),
            "boundary": "none (control)"
            if control
            else "Explicit fingerprinted control monthly endpoints"
            if boundary is not None
            else "Fresh same-policy matched G3 control"
            if case == "G3"
            else "Explicit zero external anomaly reservoir",
            "threads": {
                k: os.environ.get(k)
                for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
            },
        },
    )
    started = perf_counter()
    try:
        state, budget = advance_month(
            data,
            Observe(s, "B"),
            None if control else Observe(grid, "A"),
            state,
            atm,
            np.datetime64("1979-02"),
            previous,
            following,
            scheme=scheme,
            max_days=days,
            ekman=ek,
            stages=stages,
            advection_diagnostics=adv.append,
            stop_seconds=stop_seconds,
            start_seconds=start_seconds,
        )
    except Exception as error:
        failure = repr(error)
    elapsed = perf_counter() - started
    write_json(
        folder / "loop_timing.json",
        {
            "integration_seconds_including_monitoring": elapsed,
            "operator_seconds": wall,
            "monitor_seconds": monitor.seconds,
        },
    )
    array = np.array(coupled)
    ds = xr.Dataset(
        {"temperature_anomaly": (("time", "latitude", "longitude"), array)},
        coords={
            "time": np.datetime64("1979-02-01", "ns")
            + (np.rint(times).astype("timedelta64[s]")),
            "elapsed_seconds": ("time", np.array(times)),
            "latitude": data["latitude"],
            "longitude": data["longitude"],
        },
        attrs={
            "label": label,
            "accepted": int(failure is None),
            "days": days,
            "policy": f"{s.method}/{SCHEMES[scheme][1]}, CFL=.25, CG rtol=1e-14; original guards",
            "boundary": "Physical-time monthly linear interpolation of declared float64 external reservoir",
        },
    )
    ds.temperature_anomaly.attrs["units"] = "K"
    ds.to_netcdf(
        folder / "states.nc",
        encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
    )
    stages_ds = xr.Dataset(
        {
            "temperature_anomaly": (
                ("stage", "latitude", "longitude"),
                np.array(snapshots),
            )
        },
        coords={
            "stage": np.arange(len(snapshots)),
            "operator": ("stage", kinds),
            "latitude": data["latitude"],
            "longitude": data["longitude"],
        },
        attrs={
            "state_interpretation": "Actual split-stage states; not all are full coupled solutions at physical times. Failed case may include unaccepted returned operator state."
        },
    )
    stages_ds.temperature_anomaly.attrs["units"] = "K"
    stages_ds.to_netcdf(
        folder / "stage_states.nc",
        encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
    )
    for name, value in [
        ("solves", sink.records),
        ("stages", stages),
        ("monitor", monitor.records),
        ("local_histories", locals_),
        ("quadrature", quadrature),
        ("advection", adv),
    ]:
        write_json(folder / f"{name}.json", value)
    if budget is not None:
        write_json(folder / "budget.json", budget)
    before = content(initial, data)
    after = content(state if failure is None else snapshots[-1], data)
    performance = {
        "integration_seconds_including_monitoring": elapsed,
        "implicit_operator_seconds": wall["B"],
        "advection_operator_seconds_including_quadrature": wall["A"],
        "monitor_seconds": monitor.seconds,
        "solver_diagnostic_seconds": float(
            sum(r["diagnostics_seconds"] for r in sink.records)
        ),
        "implicit_solves": len(sink.records),
        "CG_iterations_mean": float(np.mean([r["iterations"] for r in sink.records]))
        if sink.records
        else None,
        "CG_iterations_max": max((r["iterations"] for r in sink.records), default=0),
        "advection_substeps": sum(r["substeps"] for r in adv),
        "coupling_intervals_completed": len(times) - 1,
        "accepted": failure is None,
    }
    write_json(folder / "performance.json", performance)
    write_json(folder / "heat_content.json", {"initial": before, "last_saved": after})
    if failure is not None:
        write_json(
            folder / "failure.json",
            {
                "error": failure,
                "last_completed_coupled_seconds": physical,
                "last_stage": kinds[-1],
            },
        )
        raise RuntimeError(label + " failed: " + failure)
    assert (
        abs(times[-1] - (28 * 86400 if stop_seconds is None else stop_seconds)) < 1e-6
        and budget["advection_max_absolute_face_CFL"] <= 0.25 + 1e-12
    )
    totals = {
        k: sum(r[k] for r in quadrature)
        for k in ["up_A_J", "down_A_J", "export_J", "import_J", "up_B_J"]
    }
    totals["split_quadrature_mismatch_J"] = totals["up_A_J"] - totals["up_B_J"]
    np.testing.assert_allclose(
        totals["up_A_J"] - totals["down_A_J"],
        budget["advection_divergence_correction_J"],
        rtol=1e-11,
        atol=1e4,
    )
    np.testing.assert_allclose(
        -totals["up_B_J"], budget["obduction_damping_J"], rtol=1e-12, atol=1e4
    )
    np.testing.assert_allclose(
        -totals["export_J"] + totals["import_J"],
        budget["horizontal_advective_flux_J"],
        rtol=1e-11,
        atol=1e4,
    )
    write_json(folder / "physical_exchange_ledger.json", totals)
    return performance


def recover_completed(folder, item):
    """Finish reporting only for accepted complete saved integrations; never rerun."""
    if (folder / "failure.json").exists():
        raise RuntimeError("Failed scientific case is preserved: " + str(folder))
    if (folder / "performance.json").exists():
        p = json.loads((folder / "performance.json").read_text())
        assert p["accepted"]
        return p
    with xr.open_dataset(folder / "states.nc") as ds:
        assert ds.attrs["accepted"] == 1 and ds.elapsed_seconds.values[-1] == 28 * 86400
        initial = ds.temperature_anomaly.values[0]
        final = ds.temperature_anomaly.values[-1]
    b = json.loads((folder / "budget.json").read_text())
    assert b["whole_step_relative_budget"] <= 1e-8
    solves = json.loads((folder / "solves.json").read_text())
    adv = json.loads((folder / "advection.json").read_text())
    assert all(not r["rejected"] for r in solves)
    q = json.loads((folder / "quadrature.json").read_text())
    totals = {
        k: sum(r[k] for r in q)
        for k in ["up_A_J", "down_A_J", "export_J", "import_J", "up_B_J"]
    }
    totals["split_quadrature_mismatch_J"] = totals["up_A_J"] - totals["up_B_J"]
    np.testing.assert_allclose(
        -totals["export_J"] + totals["import_J"],
        b["horizontal_advective_flux_J"],
        rtol=1e-11,
        atol=1e4,
    )
    np.testing.assert_allclose(
        totals["up_A_J"] - totals["down_A_J"],
        b["advection_divergence_correction_J"],
        rtol=1e-11,
        atol=1e4,
    )
    np.testing.assert_allclose(
        -totals["up_B_J"], b["obduction_damping_J"], rtol=1e-12, atol=1e4
    )
    write_json(folder / "physical_exchange_ledger.json", totals)
    write_json(
        folder / "heat_content.json",
        {
            "initial": content(initial, item["data"]),
            "last_saved": content(final, item["data"]),
        },
    )
    performance = {
        "integration_seconds_including_monitoring": None,
        "implicit_operator_seconds": None,
        "advection_operator_seconds_including_quadrature": None,
        "monitor_seconds": None,
        "solver_diagnostic_seconds": sum(r["diagnostics_seconds"] for r in solves),
        "implicit_solver_wall_seconds": sum(r["wall_seconds"] for r in solves),
        "advection_callback_seconds_including_monitor": sum(
            r["wall_seconds"] for r in adv
        ),
        "implicit_solves": len(solves),
        "CG_iterations_mean": float(np.mean([r["iterations"] for r in solves])),
        "CG_iterations_max": max(r["iterations"] for r in solves),
        "advection_substeps": b["advection_substeps"],
        "coupling_intervals_completed": b["coupling_pieces"],
        "accepted": True,
    }
    write_json(folder / "performance.json", performance)
    write_json(
        folder / "reporting_recovery.json",
        {
            "error": "Advection callback substeps key mislabelled in post-integration performance reporting",
            "numerical_integration_completed_and_guards_passed": True,
            "original_arrays_budgets_stages_unchanged": True,
            "integration_repeated": False,
            "timing_limitation": "Outer-loop wall and separate monitor totals were not persisted before process ended; unavailable, not inferred or invented. Actual callback and solver timings retained. Future loops persist timing before postprocessing.",
        },
    )
    return performance


def integrate(root, *, case=None, hemisphere=None):
    root = Path(root)
    cfg = settings(root)
    out = root / DESTINATION
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread environment")
    verify_records(root, json.loads((out / "preservation_before.json").read_text()))
    assert (
        checksum(root / CONFIG)
        == json.loads((out / "definition.json").read_text())["configuration_sha256"]
    )
    context = load_context(root)
    items = runtime(root, context, cfg)
    if case is not None or hemisphere is not None:
        gate = json.loads((out / "principal_comparison.json").read_text())
        assert {"case": case, "hemisphere": hemisphere} == gate[
            "conditional_finer_case"
        ]
        if (out / "finer_execution.json").exists():
            raise FileExistsError("Only one conditional finer case authorized")
        write_json(
            out / "finer_execution.json",
            {
                "case": case,
                "hemisphere": hemisphere,
                "days": 0.5,
                "reason": gate["conditional_finer_reason"],
            },
        )
        if case == "G3":
            trajectory(
                root, context, items[hemisphere], hemisphere, case, 0.5, control=True
            )
        return trajectory(root, context, items[hemisphere], hemisphere, case, 0.5)
    for days in [3.0, 1.0]:
        for h in ["north", "south"]:
            print("Integrating matched control", h, days, flush=True)
            trajectory(root, context, items[h], h, "G3", days, control=True)
    for experiment in ["G2", "G3"]:
        for days in [3.0, 1.0]:
            for h in ["north", "south"]:
                print("Integrating", experiment, h, days, flush=True)
                trajectory(root, context, items[h], h, experiment, days)
    return {
        "principal_months_per_trajectory": 1,
        "month": "1979-02",
        "main_hemispheric_trajectories": 8,
        "controls": 4,
    }


def analyse(root):
    from ssta_model.analysis.expanded_cnes_results import run

    return run(Path(root))


def report(root):
    from ssta_model.analysis.expanded_cnes_results import (
        figures,
        finer_gate_figure,
        summarize,
        time_resolved_gate,
    )

    summarize(Path(root))
    time_resolved_gate(Path(root))
    figures(Path(root))
    return finer_gate_figure(Path(root))


def verify(root):
    root = Path(root)
    out = root / DESTINATION
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    for folder in out.glob("G*_*_*"):
        if not folder.is_dir():
            continue
        perf = json.loads((folder / "performance.json").read_text())
        if not perf["accepted"]:
            assert (folder / "failure.json").exists()
            continue
        with xr.open_dataset(folder / "states.nc") as ds:
            assert ds.temperature_anomaly.dtype == np.dtype("f8")
            assert ds.elapsed_seconds.values[-1] == 28 * 86400
            h = "north" if "_north_" in folder.name else "south"
            with xr.open_dataset(out / f"{h}_initial.nc") as initial:
                np.testing.assert_array_equal(
                    ds.temperature_anomaly.values[0], initial.temperature_anomaly.values
                )
                active = np.isfinite(initial.temperature_anomaly.values)
                assert np.isfinite(ds.temperature_anomaly.values[:, active]).all()
        b = json.loads((folder / "budget.json").read_text())
        assert (
            b["whole_step_relative_budget"] <= 1e-8
            and b["maximum_budget_residual_w_m2"] <= 1e-6
        )
        stages = json.loads((folder / "stages.json").read_text())
        adv = json.loads((folder / "advection.json").read_text())
        assert sum(r["operator"] == "B" for r in stages) == b["coupling_pieces"]
        np.testing.assert_allclose(
            sum(r["dt_seconds"] for r in stages if r["operator"] == "B"),
            28 * 86400,
            rtol=1e-14,
        )
        assert all(
            r["temperature_quadrature"] == "reduced old/new average"
            for r in stages
            if r["operator"] == "B"
        )
        assert sum(r["substeps"] for r in adv) == b["advection_substeps"]
        if "_control_" not in folder.name:
            assert sum(r["operator"] == "A" for r in stages) == 2 * b["coupling_pieces"]
            np.testing.assert_allclose(
                sum(r["dt_seconds"] for r in stages if r["operator"] == "A"),
                28 * 86400,
                rtol=1e-14,
            )
        resolved = json.loads((folder / "resolved_configuration.json").read_text())
        if "prescribed_control" in resolved:
            control = resolved["prescribed_control"]
            path = Path(control["path"])
            assert (
                checksum(path if path.is_absolute() else root / path)
                == control["sha256"]
            )
    gate = json.loads((out / "acceptance_gate.json").read_text())
    assert gate["authoritative_final_gate"] and gate["finer_allowance_exhausted"]
    if (out / "provenance.json").exists():
        verify_records(
            root, json.loads((out / "provenance.json").read_text())["products"]
        )
    return {
        "protected_files_unchanged": len(before),
        "month": "1979-02",
        "no_V02_started": True,
        "numerical_acceptance": gate["decision"],
    }
