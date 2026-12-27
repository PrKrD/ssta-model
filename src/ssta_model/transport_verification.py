"""V01 diagnostic orchestration; never changes production transport or sources."""

import json
import tomllib
from pathlib import Path

from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.extended_coupling import DESTINATION as N04
from ssta_model.extended_coupling import verify as verify_n04

DESTINATION = "runs/scientific_analysis/v01_transport_verification"
CONFIG = "configs/v01_transport_verification.toml"
RHO_CP = 1025.0 * 3990.0


def settings(root):
    return tomllib.loads((Path(root) / CONFIG).read_text())


def seal(folder, root):
    write_json(
        folder / "provenance.json",
        {
            "code_sha256": code_records(root),
            "products": {
                str(p.relative_to(folder)): checksum(p)
                for p in folder.rglob("*")
                if p.is_file()
            },
        },
    )


def prepare(root):
    root = Path(root)
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("V01 evidence exists; never overwrite")
    verify_n04(root)
    before = json.loads((root / N04 / "preservation_before.json").read_text())
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / N04).rglob("*")
            if p.is_file()
        }
    )
    source = Path(settings(root)["gap_feasibility"]["source"])
    manifest = json.loads(
        (
            root / "data/processed/mean_circulation_era5_1979_2025.manifest.json"
        ).read_text()
    )
    assert checksum(source) == manifest["source_fingerprints"][str(source)]["sha256"]
    before[str(source)] = checksum(source)
    for directory in ["runs/paint_drop_audit"]:
        before.update(
            {
                str(p.relative_to(root)): checksum(p)
                for p in (root / directory).rglob("*")
                if p.is_file()
            }
        )
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "preservation_before.json", before)
    write_json(
        out / "definition.json",
        {
            "configuration": settings(root),
            "configuration_sha256": checksum(root / CONFIG),
            "code_sha256": code_records(root),
            "physical_target": "Temperature anomaly vertically averaged over geographically varying fixed late-winter H; not strictly SST. ERA5 agreement is not an acceptance criterion.",
            "acceptance": "Original numerical guards; appropriate heat/volume balance, shared-face cancellation, finite states and no unexplained scale-aware drift. No positivity assumption for arbitrary-step CN.",
            "authoritative_MDT_sha256": checksum(source),
        },
    )
    print(
        "Existing N04 and all earlier science verified; exact original MDT available",
        flush=True,
    )


def controlled(root):
    from ssta_model.analysis.transport_verification import controlled as run

    root = Path(root)
    folder = run(root, root / DESTINATION)
    seal(folder, root)


def real(root):
    """One 12-month diffusion drop and two 90-day fixed-mean transport drops."""
    import numpy as np
    import xarray as xr

    from ssta_model.analysis.transport_tendencies import write_csv
    from ssta_model.analysis.transport_verification import (
        ProbeGrid,
        content,
        process_interval,
    )
    from ssta_model.core.preview import diffusion_stepper
    from ssta_model.historical_transport import load_context

    root = Path(root)
    out = root / DESTINATION
    folder = out / "real"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    item = context["hemispheres"]["north"]
    data = item["data"]
    valid = data["active"]
    volume = (data["area"] * data["H"])[valid]
    old = json.loads(
        (
            context["baseline"].parent / "atlantic_paint_drop/diagnostics.json"
        ).read_text()
    )
    selected = np.array(old["initial_square"]["cells_row_column"])
    initial = np.where(valid, 0.0, np.nan)
    initial[selected[:, 0], selected[:, 1]] = 1.0
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(root),
            "initial_patch": old["initial_square"],
            "masked_advection": item["grid"].operator_identity(),
            "geometry": "N03 original 0.5-degree computational volumes, exact sums of active native 0.25-degree A*H; never display tiles",
            "physical_target": "Fixed-H layer temperature anomaly",
            "fixed_sources": "All non-transport sources off; kappa=1000 m2/s only for diffusion case",
            "settings": settings(root),
        },
    )
    for case in ["diffusion_12months", "advection_90days", "paired_90days"]:
        diffusion = case.startswith("diffusion")
        paired = case.startswith("paired")
        s = diffusion_stepper(
            item["geometry"],
            data,
            0.0,
            1000.0 if diffusion else 0.0,
            None
            if not paired
            else np.where(
                item["exchange"]["supported"], item["exchange"]["lambda"], 0.0
            ),
        )
        s.method = "crank_nicolson"
        s.rtol = 1e-14
        grid = ProbeGrid(
            data["area"] * data["H"],
            data["core"],
            data["east"],
            data["south"],
            kernel=item["grid"].kernel,
            connectivity=item["grid"].connectivity,
        )
        state = initial.copy()
        states = [state.copy()]
        times = [np.datetime64("1979-02-01", "s")]
        metrics = [
            {"timestamp": str(times[0]), "elapsed_days": 0.0, **content(state, data)}
        ]
        budgets = []
        stages = []
        stop = (
            np.datetime64("1980-02-01", "s")
            if diffusion
            else times[0] + np.timedelta64(90, "D")
        )
        now = times[0]
        try:
            while now < stop:
                end = min(
                    (now.astype("datetime64[M]") + 1).astype("datetime64[s]"), stop
                )
                duration = float((end - now) / np.timedelta64(1, "s"))
                pieces = int(np.ceil(duration / (3 * 86400)))
                dt = duration / pieces
                for k in range(pieces):
                    before = state
                    if diffusion:
                        state, info = s.step(before, np.zeros_like(before), dt)
                        avg = s.ledger_temperature(before, state)
                        g = s.geometry
                        pooled = g.reduce(avg, s.native_mass) / g.mass
                        work = -RHO_CP * dt * float(g.exchange(pooled).sum())
                        change = RHO_CP * float(
                            np.sum(volume * (state[valid] - before[valid]))
                        )
                        normal = max(
                            abs(change),
                            abs(work),
                            RHO_CP
                            * float(np.sum(volume * abs(state[valid] - before[valid]))),
                            1.0,
                        )
                        if abs(change - work) / normal > 1e-10:
                            raise RuntimeError(
                                "Diffusion physical heat accounting failed"
                            )
                        b = {
                            "diffusion_J": work,
                            "heat_change_J": change,
                            "residual_J": change - work,
                            "relative_residual": abs(change - work) / normal,
                            **info,
                        }
                    else:
                        state, b, ss = process_interval(
                            data, grid, s, state, dt, paired=paired
                        )
                        for v in ss:
                            v.update(
                                interval_index=len(budgets),
                                month=str(now.astype("datetime64[M]")),
                            )
                        stages.extend(ss)
                    instant = now + np.timedelta64(int(round((k + 1) * dt)), "s")
                    b.update(
                        start=str(now + np.timedelta64(int(round(k * dt)), "s")),
                        end=str(instant),
                        dt_seconds=dt,
                    )
                    budgets.append(b)
                    states.append(state.copy())
                    times.append(instant)
                    metrics.append(
                        {
                            "timestamp": str(instant),
                            "elapsed_days": float(
                                (instant - times[0]) / np.timedelta64(1, "D")
                            ),
                            **content(state, data),
                        }
                    )
                now = end
            assert times[-1] == stop
        except RuntimeError as error:
            write_json(
                folder / f"{case}_failure.json",
                {"error": str(error), "completed_intervals": len(budgets)},
            )
            raise
        finally:
            ds = xr.Dataset(
                {
                    "temperature_anomaly": (
                        ("time", "latitude", "longitude"),
                        np.array(states),
                    ),
                    "H": (("latitude", "longitude"), data["H"]),
                    "area": (("latitude", "longitude"), data["area"]),
                    "active": (("latitude", "longitude"), valid.astype("i1")),
                },
                coords={
                    "time": np.array(times),
                    "latitude": data["latitude"],
                    "longitude": data["longitude"],
                },
                attrs={
                    "physical_target": "Fixed late-winter H averaged temperature anomaly",
                    "case": case,
                    "incoming_anomaly_K": 0.0,
                    "implicit_method": "crank_nicolson",
                    "splitting": "ABA for paired transport",
                    "cg_rtol": 1e-14,
                    "maximum_coupling_days": 3.0,
                },
            )
            ds.temperature_anomaly.attrs["units"] = "K"
            ds.H.attrs["units"] = "m"
            ds.area.attrs["units"] = "m2"
            ds.to_netcdf(
                folder / f"{case}.nc",
                encoding={k: {"zlib": True, "complevel": 4} for k in ds.data_vars},
            )
            write_json(folder / f"{case}_budgets.json", budgets)
            write_json(folder / f"{case}_stages.json", stages)
            write_csv(folder / f"{case}_metrics.csv", metrics)
        print(
            case,
            len(states),
            metrics[0]["signed_heat_J"],
            metrics[-1]["signed_heat_J"],
            flush=True,
        )
    seal(folder, root)


def paint(root):
    """Reanalyse all 262 saved states and exact ledgers; never integrate old drops."""
    import numpy as np

    from ssta_model.analysis.transport_tendencies import write_csv
    from ssta_model.analysis.transport_verification import content
    from ssta_model.historical_transport import load_context
    from ssta_model.pinned_experiments import verify_pinned

    root = Path(root)
    folder = root / DESTINATION / "paint"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    summary = []
    for region, h in [
        ("atlantic", "north"),
        ("north_pacific", "north"),
        ("south_atlantic", "south"),
        ("southern_indian", "south"),
    ]:
        source = root / f"runs/pinned_experiments/{region}_paint_drop"
        verify_pinned(source / "variable")
        saved = json.loads((source / "diagnostics.json").read_text())
        data = context["hemispheres"][h]["data"]
        with np.load(source / "variable/states.npz") as ds:
            states = ds["anomaly"]
            times = ds["timestamps"]
        ledgers = saved["variable"]["intervals"]
        records = []
        position = 0
        export = correction = 0.0
        for state, time in zip(states, times):
            while (
                position < len(ledgers)
                and np.datetime64(ledgers[position]["end"]) <= time
            ):
                export += ledgers[position]["external_outward_K_m3"] * RHO_CP
                correction += ledgers[position]["divergence_correction_K_m3"] * RHO_CP
                position += 1
            c = content(state, data)
            residual = (
                c["signed_heat_J"]
                - content(states[0], data)["signed_heat_J"]
                + export
                - correction
            )
            scale = max(
                abs(c["signed_heat_J"] - content(states[0], data)["signed_heat_J"]),
                abs(export),
                abs(correction),
                1.0,
            )
            if abs(residual) / scale > 1e-10:
                raise ValueError("Original paint budget unexplained")
            records.append(
                {
                    "timestamp": str(time),
                    "elapsed_days": float((time - times[0]) / np.timedelta64(1, "D")),
                    **c,
                    "cumulative_external_net_export_J": export,
                    "cumulative_divergence_correction_J": correction,
                    "residual_J": residual,
                    "relative_residual": abs(residual) / scale,
                }
            )
        write_csv(folder / f"{region}.csv", records)
        first, last = records[0], records[-1]
        summary.append(
            {
                "region": region,
                "initial_heat_J": first["signed_heat_J"],
                "final_heat_J": last["signed_heat_J"],
                "percent_initial_remaining": 100
                * last["signed_heat_J"]
                / first["signed_heat_J"],
                "cumulative_export_J": export,
                "cumulative_import_J": 0.0,
                "cumulative_divergence_correction_J": correction,
                "maximum_relative_residual": max(
                    v["relative_residual"] for v in records
                ),
                "final_residual_J": last["residual_J"],
                "initial_peak_K": first["peak_K"],
                "final_peak_K": last["peak_K"],
                "initial_spread_km": first["absolute_spread_km"],
                "final_spread_km": last["absolute_spread_km"],
                "incoming_boundary": "Exactly zero by original prescription; hence signed net outward ledger equals cumulative signed export. No geographical split inferred.",
                "original_integrity_sha256": checksum(source / "integrity.json"),
            }
        )
    write_json(folder / "summary.json", summary)
    seal(folder, root)


def coverage(root):
    from ssta_model.analysis.transport_coverage import run

    root = Path(root)
    folder = run(root, root / DESTINATION)
    seal(folder, root)


def supplement(root):
    from ssta_model.analysis.transport_verification import supplement as run

    root = Path(root)
    folder = run(root, root / DESTINATION)
    seal(folder, root)


def gaps(root):
    from ssta_model.analysis.transport_gap_feasibility import run

    root = Path(root)
    folder = run(root, root / DESTINATION)
    seal(folder, root)


def figures(root):
    from ssta_model.analysis.physical_transport_figures import run as plot
    from ssta_model.analysis.physical_transport_results import run

    root = Path(root)
    out = root / DESTINATION
    folder = run(root, out)
    plot(root, out, folder)
    seal(folder, root)


def completion(root):
    from ssta_model.analysis.transport_diagnostic_completion import run

    root = Path(root)
    folder = run(root, root / DESTINATION)
    seal(folder, root)


def verify(root):
    """Read-only V01 accepted-state, source, heat-ledger and preservation checks."""
    import numpy as np
    import xarray as xr

    from ssta_model.historical_transport import load_context, verify_records

    root = Path(root)
    out = root / DESTINATION
    definition = json.loads((out / "definition.json").read_text())
    assert checksum(root / CONFIG) == definition["configuration_sha256"]
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    for name, digest in definition["code_sha256"].items():
        if "/physics/" in name or "/core/" in name:
            assert checksum(root / name) == digest
    for phase in [
        "controlled",
        "controlled_supplement",
        "real",
        "paint",
        "coverage",
        "gaps",
        "assessment",
        "diagnostic_completion",
    ]:
        folder = out / phase
        verify_records(
            folder, json.loads((folder / "provenance.json").read_text())["products"]
        )
    context = load_context(root)
    data = context["hemispheres"]["north"]["data"]
    valid = data["active"]
    v = (data["area"] * data["H"])[valid]
    selected = np.array(
        json.loads(
            (
                context["baseline"].parent / "atlantic_paint_drop/diagnostics.json"
            ).read_text()
        )["initial_square"]["cells_row_column"]
    )
    initial = np.where(valid, 0.0, np.nan)
    initial[selected[:, 0], selected[:, 1]] = 1.0
    max_stage = 0.0
    max_residual_J = 0.0
    max_relative = 0.0
    max_diff_physical = 0.0
    maximum_reconstructed_CFL = 0.0
    cases = {}
    for case, days in [
        ("diffusion_12months", 365),
        ("advection_90days", 90),
        ("paired_90days", 90),
    ]:
        with xr.open_dataset(out / "real" / f"{case}.nc") as ds:
            state = ds.temperature_anomaly.values
            assert (
                state.dtype == np.dtype("f8")
                and ds.temperature_anomaly.attrs["units"] == "K"
            )
            np.testing.assert_array_equal(state[0], initial)
            for key in ["H", "area", "active", "latitude", "longitude"]:
                np.testing.assert_array_equal(ds[key], data[key])
            assert (
                np.isfinite(state[:, valid]).all()
                and not np.isfinite(state[:, ~valid]).any()
            )
            assert ds.time.values[-1] - ds.time.values[0] == np.timedelta64(days, "D")
            heat = RHO_CP * np.sum(state[:, valid] * v, axis=1)
            absolute0 = RHO_CP * float(np.sum(abs(state[0, valid]) * v))
            if case.startswith("diffusion"):
                norm = np.sum(v * state[:, valid] ** 2, axis=1)
                assert np.all(np.diff(norm) <= 1e-12 * norm[0])
        b = json.loads((out / "real" / f"{case}_budgets.json").read_text())
        stages = json.loads((out / "real" / f"{case}_stages.json").read_text())
        assert len(b) == len(state) - 1
        np.testing.assert_allclose(
            sum(row["dt_seconds"] for row in b), days * 86400.0, rtol=1e-14, atol=1e-7
        )
        expected = []
        for i, row in enumerate(b):
            if case.startswith("diffusion"):
                net = row["diffusion_J"]
                max_diff_physical = max(
                    max_diff_physical, row["maximum_budget_residual_w_m2"]
                )
                assert (
                    row["maximum_budget_residual_w_m2"] <= 1e-6
                    and row["solver_relative_residual"] <= 1e-10
                )
                max_stage = max(max_stage, row["relative_residual"])
            else:
                net = (
                    -row["external_export_J"]
                    + row["external_import_J"]
                    + row["divergence_correction_J"]
                    - row["vertical_up_removal_J"]
                )
                ss = [s for s in stages if s["interval_index"] == i]
                assert [s["operator"] for s in ss] == (
                    ["A", "B", "A"] if case.startswith("paired") else ["A", "A"]
                )
                rate = float(
                    context["hemispheres"]["north"]["grid"].absolute_rate.max()
                )
                for stage in ss:
                    if stage["operator"] == "A":
                        steps = max(
                            1, int(np.ceil(stage["dt_seconds"] / (0.25 / rate)))
                        )
                        maximum_reconstructed_CFL = max(
                            maximum_reconstructed_CFL,
                            stage["dt_seconds"] / steps * rate,
                        )
                for key in [
                    "external_export_J",
                    "external_import_J",
                    "divergence_correction_J",
                    "vertical_up_removal_J",
                    "up_A_diagnostic_J",
                    "down_A_diagnostic_J",
                ]:
                    np.testing.assert_allclose(
                        sum(s[key] for s in ss), row[key], rtol=1e-14, atol=1e-5
                    )
                if case.startswith("paired"):
                    np.testing.assert_allclose(
                        net,
                        -row["external_export_J"]
                        + row["external_import_J"]
                        - row["down_A_diagnostic_J"]
                        + row["split_quadrature_mismatch_J"],
                        rtol=1e-12,
                        atol=1e-2,
                    )
                max_stage = max(max_stage, max(s["relative_residual"] for s in ss))
            expected.append(net)
        residual = heat[-1] - heat[0] - sum(expected)
        relative = abs(residual) / max(absolute0, sum(abs(t) for t in expected), 1.0)
        assert relative <= 1e-10
        max_residual_J = max(max_residual_J, abs(residual))
        max_relative = max(max_relative, relative)
        cases[case] = {
            "states": len(state),
            "actual_days": days,
            "initial_heat_J": float(heat[0]),
            "final_heat_J": float(heat[-1]),
            "residual_J": float(residual),
            "relative_to_absolute_initial_content": relative,
        }
    assert max_stage <= 1e-10 and maximum_reconstructed_CFL <= 0.25 + 1e-12
    for region in ["atlantic", "north_pacific", "south_atlantic", "southern_indian"]:
        source = root / f"runs/pinned_experiments/{region}_paint_drop"
        saved = json.loads((source / "diagnostics.json").read_text())
        assert saved["static_identity"] == context["cache"].name
        h = "north" if region in ["atlantic", "north_pacific"] else "south"
        with np.load(source / "variable/states.npz") as original:
            for key in ["latitude", "longitude", "core", "active"]:
                np.testing.assert_array_equal(
                    original[key], context["hemispheres"][h]["data"][key]
                )
    for row in json.loads((out / "paint/summary.json").read_text()):
        assert row["maximum_relative_residual"] <= 1e-10
    for h in ["north", "south"]:
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_masks.nc") as ds:
            np.testing.assert_array_equal(
                ds.core.values == 1, context["hemispheres"][h]["data"]["core"]
            )
            assert not np.any(
                (ds.donor_candidate.values == 1) & (ds.known_outer_faces.values == 0)
            )
        with xr.open_dataset(out / "coverage" / f"coarse_{h}_faces.nc") as ds:
            assert np.isfinite(ds.open_outward_m3_s).all()
            assert np.all(ds.open_outside_has_complete_known_faces.values == 1)
    for row in json.loads(
        (
            out / "controlled_supplement/independent_shared_face_cancellation.json"
        ).read_text()
    ):
        assert row["relative_to_absolute_face_transport"] < 1e-12
    cn = json.loads(
        (out / "controlled_supplement/CN_large_step_counterexample.json").read_text()
    )
    assert not cn["positivity_preserved"]
    nearzero = json.loads(
        (out / "controlled_supplement/closed_signed_zero_content.json").read_text()
    )
    assert nearzero["relative_to_absolute_content"] < 1e-12
    nearzero_global_delta = (
        nearzero["final_signed_heat_J"] - nearzero["initial_signed_heat_J"]
    )
    nearzero_global_relative = (
        abs(nearzero_global_delta) / nearzero["initial_absolute_heat_J"]
    )
    assert nearzero_global_relative < 1e-12
    assert (
        json.loads((out / "controlled/A5_A6_boundaries_constants.json").read_text())[
            "constant_diffusion_production_guard_rejection"
        ]
        is not None
    )
    assert len(list((out / "assessment").glob("0[1-7]_*.png"))) == 7
    final = out / "provenance.json"
    if final.exists():
        verify_records(out, json.loads(final.read_text())["products"])
    return {
        "protected_original_files_unchanged": len(before),
        "real_cases": cases,
        "maximum_real_heat_residual_J": max_residual_J,
        "nearzero_difference_of_global_reductions_J": nearzero_global_delta,
        "nearzero_global_relative_to_absolute_content": nearzero_global_relative,
        "nearzero_sum_of_cell_changes_J": nearzero["signed_change_J"],
        "maximum_scale_aware_real_heat_residual": max_relative,
        "maximum_real_stage_relative": max_stage,
        "maximum_recorded_diffusion_physical_W_m2": max_diff_physical,
        "maximum_reconstructed_fixed_face_CFL": maximum_reconstructed_CFL,
        "CFL_basis": "Exact saved A-stage durations and unchanged fixed-face absolute rate with original deterministic subcycling; runtime guards also enforced. Not inferred from monthly anomaly fields.",
        "old_paint_drops_reused": 4,
        "withheld_known_source_cases": 6,
        "scientific_figure_families": 7,
        "nullspace_rejection_retained": True,
        "original_active_domain_and_core_unchanged": True,
        "authoritative_inputs_and_Cesium_unchanged": True,
        "no_production_transport_change": True,
    }
