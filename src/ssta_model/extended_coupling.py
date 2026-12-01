"""Small N04 interval-only screen reusing the verified N02/N03 numerical path."""

import json
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, write_json
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.data.refined_baseline_display import verify_publication as verify_n03
from ssta_model.higher_order_coupling import DESTINATION as N02
from ssta_model.historical_transport import load_context

DESTINATION = "runs/scientific_analysis/n04_extended_coupling"
CONFIG = "configs/n04_extended_coupling.toml"
N03 = "runs/scientific_analysis/n03_refined_baseline"
N03_PACKAGE = "runs/pinned_experiments/n03_refined_baseline"


def settings(root):
    return tomllib.loads((Path(root) / CONFIG).read_text())


def reference_path(root, h, days, first=1):
    phase = (
        "higher_reference"
        if days == 0.125
        else "refinement"
        if days == 0.25
        else "screen"
    )
    return Path(root) / N02 / phase / f"c2_{h}_{first}_{days}.nc"


def compatible_references(root, context):
    records = {}
    for h, item in context["hemispheres"].items():
        for days in [0.125, 0.25, 1.0, 3.0]:
            path = reference_path(root, h, days)
            with xr.open_dataset(path) as ds:
                p = json.loads(ds.attrs["parameters_json"])
                assert (
                    p["implicit_method"] == "crank_nicolson"
                    and p["composition"] == "ABA"
                )
                assert p["cg_rtol"] == 1e-14 and p["max_coupling_days"] == days
                assert (
                    ds.sst_anomaly.dtype == np.dtype("f8")
                    and ds.sst_anomaly.attrs["units"] == "K"
                )
                np.testing.assert_array_equal(
                    ds.sst_anomaly[0], item["data"]["initial"]
                )
                np.testing.assert_array_equal(
                    ds.time, (BASELINE_MONTHS[:3] + 1).astype("datetime64[ns]")
                )
                for k in ["latitude", "longitude"]:
                    np.testing.assert_array_equal(ds[k], item["data"][k])
                for k in [
                    "gamma_w_m2_k",
                    "kappa_m2_s",
                    "advection",
                    "obduction",
                    "ekman_forcing",
                    "ekman_mean_gradient",
                    "atmospheric_forcing",
                    "obduction_scheme",
                ]:
                    assert p[k] == configuration(root)[1][k]
            records[str(path.relative_to(root))] = checksum(path)
    return records


def prepare(root):
    root = Path(root)
    out = root / DESTINATION
    if out.exists():
        raise FileExistsError("N04 evidence exists; no overwrite")
    verify_n03(root)
    context = load_context(root)
    refs = compatible_references(root, context)
    before = json.loads((root / N03 / "preservation_before.json").read_text())
    for name in [N03, N03_PACKAGE]:
        before.update(
            {
                str(p.relative_to(root)): checksum(p)
                for p in (root / name).rglob("*")
                if p.is_file()
            }
        )
    before["configs/pinned_experiments.toml"] = checksum(
        root / "configs/pinned_experiments.toml"
    )
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "preservation_before.json", before)
    write_json(
        out / "definition.json",
        {
            "configuration": settings(root),
            "configuration_sha256": checksum(root / CONFIG),
            "physical_parameters": configuration(root)[1],
            "reference_records": refs,
            "code_sha256": code_records(root),
            "principal_boundary": "Exact original baseline float64 control; N03 recomputed control explicitly excluded",
            "baseline_instrumentation_repeats": "Two three-day instrumentation repeats only; require bitwise identity with N02; no redundant state archive",
            "confirmation": "Conditional only: all masks/endpoints pass and meaningful matched production speedup; no five-year runs",
        },
    )
    print("N03 protected products and all eight N02 references verified", flush=True)


class StageMonitor:
    """Read-only N02/N03 scalar diagnostics after each actual A/B split stage."""

    def __init__(self, item, s):
        from ssta_model.refined_baseline import high_mode

        self.item = item
        self.s = s
        self.mode = high_mode(s)
        self.normal = float(np.sum(s.geometry.mass * self.mode**2))
        self.records = []
        self.month = None
        self.seconds = {"A": 0.0, "B": 0.0, "initial": 0.0}

    def sample(self, state, kind, dt):
        from time import perf_counter

        from ssta_model.analysis.higher_order_coupling import roughness
        from ssta_model.boundary_consistency import gradient_magnitude

        started = perf_counter()
        s = self.s
        data = self.item["data"]
        g = s.geometry
        reduced = g.reduce(state, s.native_mass) / g.mass
        r, m = roughness(state, self.item)
        gradient = gradient_magnitude(state, data)
        use = np.isfinite(gradient) & data["active"]
        self.records.append(
            {
                "month": self.month,
                "stage_index": len(self.records),
                "operator": kind,
                "dt_seconds": float(dt),
                "high_mode_projection_K": float(
                    np.sum(g.mass * reduced * self.mode) / self.normal
                ),
                "volume_weighted_square_norm_K2_m3": float(np.sum(g.mass * reduced**2)),
                "neighbour_contrast_rms_K": r,
                "neighbour_contrast_maximum_K": m,
                "gradient_rms_K_100km": float(
                    np.sqrt(np.average(gradient[use] ** 2, weights=data["area"][use]))
                    * 1e5
                ),
                "minimum_K": float(state[data["active"]].min()),
                "maximum_K": float(state[data["active"]].max()),
            }
        )
        self.seconds[kind] += perf_counter() - started

    def proxy(self, actual, kind):
        monitor = self

        class Proxy:
            def __getattr__(self, name):
                return getattr(actual, name)

            def step(self, *args, **kwargs):
                result = actual.step(*args, **kwargs)
                monitor.sample(result[0], kind, args[2] if kind == "B" else args[1])
                return result

        return Proxy()


def instrumented_window(context, p, h, days, label, first=1):
    from time import perf_counter

    from ssta_model.core.higher_order_coupling import advance_month
    from ssta_model.numerical_convergence import SolverSink, forcing, stepper

    item = context["hemispheres"][h]
    data = item["data"]
    sink = SolverSink(item, label)
    s = stepper(item, p, 1e-14, sink)
    s.method = "crank_nicolson"
    observer = StageMonitor(item, s)
    grid = observer.proxy(item["grid"], "A")
    implicit = observer.proxy(s, "B")
    state = item["baseline"].sst_anomaly.values[first - 1].copy()
    states = [state.copy()]
    observer.sample(state, "initial", 0.0)
    stages = []
    budgets = []
    adv = []
    failure = None
    started = perf_counter()
    try:
        for i in range(first, first + 2):
            sink.begin_month(BASELINE_MONTHS[i])
            observer.month = str(BASELINE_MONTHS[i])
            state, b = advance_month(
                data,
                implicit,
                grid,
                state,
                forcing(context, h, i),
                BASELINE_MONTHS[i],
                item["baseline"].control_boundary.values[i - 1],
                item["baseline"].control_boundary.values[i],
                scheme="c2",
                max_days=days,
                ekman=item["baseline"].ekman_mean_gradient_forcing.values[i],
                stages=stages,
                advection_diagnostics=adv.append,
            )
            states.append(state.copy())
            budgets.append(b)
    except RuntimeError as error:
        failure = str(error)
    wall = perf_counter() - started
    solves = sink.records
    monitor_seconds = observer.seconds["A"] + observer.seconds["B"]
    solver_diag = sum(v["diagnostics_seconds"] for v in solves)
    performance = {
        "label": label,
        "hemisphere": h,
        "days": days,
        "accepted": failure is None,
        "error": failure,
        "wall_seconds": wall,
        "implicit_seconds": sum(v["wall_seconds"] for v in solves),
        "advection_seconds": sum(v["wall_seconds"] for v in adv)
        - observer.seconds["A"],
        "matrix_setup_seconds": sum(v["matrix_setup_seconds"] for v in solves),
        "solver_diagnostics_seconds": solver_diag,
        "stage_monitor_seconds": monitor_seconds,
        "diagnostics_seconds": solver_diag + monitor_seconds,
        "coupling_intervals": sum(v["coupling_pieces"] for v in budgets),
        "implicit_solves": len(solves),
        "advection_substeps": sum(v["advection_substeps"] for v in budgets),
        "mean_cg_iterations": float(np.mean([v["iterations"] for v in solves]))
        if solves
        else None,
        "maximum_cg_iterations": max((v["iterations"] for v in solves), default=None),
        "failed_solves": sum(v["rejected"] for v in solves),
        "retries": 0,
        "actual_calendar": [
            {
                "month": v["month"],
                "count": v["coupling_pieces"],
                "actual_days": v["coupling_dt_seconds"] / 86400,
            }
            for v in budgets
        ],
    }
    return np.array(states), budgets, stages, solves, observer.records, performance


def save_case(folder, item, first, days, label, result, *, save_state=True):
    state, budgets, stages, solves, monitor, performance = result
    for suffix, value in [
        ("budgets", budgets),
        ("stages", stages),
        ("solves", solves),
        ("monitor", monitor),
        ("performance", performance),
    ]:
        write_json(folder / f"{label}_{suffix}.json", value)
    if save_state and performance["accepted"]:
        data = item["data"]
        ds = xr.Dataset(
            {"sst_anomaly": (("time", "latitude", "longitude"), state)},
            coords={
                "time": (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype(
                    "datetime64[ns]"
                ),
                "month": ("time", BASELINE_MONTHS[first - 1 : first + 2].astype(str)),
                "latitude": data["latitude"],
                "longitude": data["longitude"],
            },
            attrs={
                "first_index": first,
                "hemisphere": performance["hemisphere"],
                "maximum_coupling_days": days,
                "implicit_method": "crank_nicolson",
                "splitting": "ABA",
                "cg_rtol": 1e-14,
                "boundary": "Frozen original float64 control; exact N02 convention",
            },
        )
        ds.sst_anomaly.attrs["units"] = "K"
        ds.to_netcdf(
            folder / f"{label}.nc",
            encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
        )
    return performance


def seal(folder):
    write_json(
        folder / "provenance.json",
        {"products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()}},
    )


def screen(root):
    import os

    from ssta_model.analysis.higher_order_coupling import read

    root = Path(root)
    out = root / DESTINATION
    cfg = settings(root)
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread settings")
    definition = json.loads((out / "definition.json").read_text())
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N04 definition changed")
    context = load_context(root)
    p = configuration(root)[1]
    compatible_references(root, context)
    folder = out / "screen"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(root),
            "configuration_sha256": checksum(root / CONFIG),
            "threads": 1,
        },
    )
    for days in [3.0, *cfg["screen"]["coupling_days"]]:
        for h, item in context["hemispheres"].items():
            label = f"c2_{h}_1_{days}"
            result = instrumented_window(context, p, h, days, label)
            if days == 3.0 and result[-1]["accepted"]:
                np.testing.assert_array_equal(
                    result[0], read(reference_path(root, h, 3.0))
                )
                result[-1]["bitwise_matches_existing_N02_states"] = True
            perf = save_case(
                folder, item, 1, days, label, result, save_state=days != 3.0
            )
            print(label, perf["accepted"], perf["wall_seconds"], flush=True)
    seal(folder)


def benchmark(root):
    """Paired timing repetitions only; diagnostics off, mandatory guards retained."""
    import os

    from ssta_model.analysis.higher_order_coupling import read
    from ssta_model.higher_order_coupling import window

    root = Path(root)
    out = root / DESTINATION
    cfg = settings(root)
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Single-thread benchmark required")
    decision = json.loads((out / "assessment/decision.json").read_text())
    candidate = decision["production_benchmark_days"]
    if candidate is None:
        raise ValueError("No guard-passing longer policy to benchmark")
    context = load_context(root)
    p = configuration(root)[1]
    dest = out / "production_timing"
    dest.mkdir(exist_ok=False)
    write_json(
        dest / "definition.json",
        {
            "repeats": cfg["performance"]["production_repeats"],
            "days": [3.0, candidate],
            "same_diagnostics": False,
            "mandatory_physical_guards": True,
            "code_sha256": code_records(root),
            "order": "Alternate policy order across repeat, pair both hemispheres; no redundant state archives",
        },
    )
    rows = []
    for repeat in range(cfg["performance"]["production_repeats"]):
        for days in [3.0, candidate] if repeat % 2 == 0 else [candidate, 3.0]:
            for h in ["north", "south"]:
                label = f"repeat_{repeat}_{h}_{days}"
                state, budgets, stages, solves, perf = window(
                    context, p, h, 1, days, "c2", label, diagnostics=False
                )
                expected = read(
                    reference_path(root, h, 3.0)
                    if days == 3
                    else out / "screen" / f"c2_{h}_1_{days}.nc"
                )
                if not perf["accepted"]:
                    write_json(dest / f"{label}_failure.json", perf)
                    raise RuntimeError("Production repetition failed original guard")
                np.testing.assert_array_equal(state, expected)
                perf.update(
                    hemisphere=h, repeat=repeat, bitwise_matches_scientific_states=True
                )
                rows.append(perf)
                write_json(
                    dest / f"{label}.json", {"performance": perf, "budgets": budgets}
                )
    means = {
        str(days): float(
            np.mean(
                [
                    sum(
                        r["wall_seconds"]
                        for r in rows
                        if r["days"] == days and r["repeat"] == rep
                    )
                    for rep in range(cfg["performance"]["production_repeats"])
                ]
            )
        )
        for days in [3.0, candidate]
    }
    speedup = means["3.0"] / means[str(candidate)]
    confirm = (
        bool(decision["accuracy_passing_longer_days"])
        and speedup >= cfg["performance"]["minimum_meaningful_speedup"]
    )
    write_json(
        dest / "summary.json",
        {
            "global_two_month_mean_seconds": means,
            "candidate_days": candidate,
            "speedup": speedup,
            "runtime_reduction_percent": 100 * (1 - 1 / speedup),
            "matched_diagnostics": True,
            "all_repeats_bitwise_identical": True,
            "confirmation_gate_passed": confirm,
            "stop_without_confirmation": not confirm,
            "reason": "Accuracy failed"
            if not decision["accuracy_passing_longer_days"]
            else "Meaningful speed gain"
            if confirm
            else "Insufficient measured speed advantage",
        },
    )
    seal(dest)
    print(json.dumps(json.loads((dest / "summary.json").read_text()), indent=2))


def verify(root):
    """Read-only preservation, actual clocks/ledgers, sources and solver guards."""
    import math

    from ssta_model.analysis.numerical_convergence import ENERGIES
    from ssta_model.historical_transport import verify_records
    from ssta_model.numerical_convergence import forcing

    root = Path(root)
    out = root / DESTINATION
    definition = json.loads((out / "definition.json").read_text())
    before = json.loads((out / "preservation_before.json").read_text())
    verify_records(root, before)
    assert checksum(root / CONFIG) == definition["configuration_sha256"]
    assert configuration(root)[1] == definition["physical_parameters"]
    context = load_context(root)
    verify_records(root, definition["reference_records"])
    execution = json.loads((out / "screen/execution.json").read_text())
    for name, digest in execution["code_sha256"].items():
        if name.startswith("src/ssta_model/core/"):
            assert checksum(root / name) == digest
    for phase in ["screen", "assessment", "production_timing"]:
        verify_records(
            out / phase,
            json.loads((out / phase / "provenance.json").read_text())["products"],
        )
    assert len(list((out / "screen").glob("*.nc"))) == 10
    max_heat = max_stage = max_physical = max_relative = max_cfl = max_source = (
        max_advective
    ) = 0.0
    solves = 0
    for perf_path in (out / "screen").glob("*_performance.json"):
        p = json.loads(perf_path.read_text())
        label = p["label"]
        h = p["hemisphere"]
        item = context["hemispheres"][h]
        data = item["data"]
        active = data["active"]
        days = p["days"]
        assert p["accepted"] and p["retries"] == 0
        if days == 3.0:
            assert p["bitwise_matches_existing_N02_states"]
        else:
            with xr.open_dataset(out / "screen" / f"{label}.nc") as ds:
                assert (
                    ds.sst_anomaly.dtype == np.dtype("f8")
                    and ds.sst_anomaly.attrs["units"] == "K"
                )
                np.testing.assert_array_equal(
                    ds.time, (BASELINE_MONTHS[:3] + 1).astype("datetime64[ns]")
                )
                for key in ["latitude", "longitude"]:
                    np.testing.assert_array_equal(ds[key], data[key])
                np.testing.assert_array_equal(ds.sst_anomaly[0], data["initial"])
                assert (
                    np.isfinite(ds.sst_anomaly.values[:, active]).all()
                    and not np.isfinite(ds.sst_anomaly.values[:, ~active]).any()
                )
        events = json.loads((out / "screen" / f"{label}_solves.json").read_text())
        solves += len(events)
        for e in events:
            assert not e["rejected"] and e["cg_status"] == 0 and e["cg_rtol"] == 1e-14
            max_physical = max(max_physical, e["physical_maximum_W_m2"])
            max_relative = max(max_relative, e["physical_norm_relative_residual"])
        budgets = json.loads((out / "screen" / f"{label}_budgets.json").read_text())
        assert len(budgets) == 2
        stages = json.loads((out / "screen" / f"{label}_stages.json").read_text())
        monitor = json.loads((out / "screen" / f"{label}_monitor.json").read_text())
        assert len(monitor) == 1 + len(stages)
        assert all(
            np.isfinite(v[k])
            for v in monitor
            for k in [
                "high_mode_projection_K",
                "neighbour_contrast_rms_K",
                "gradient_rms_K_100km",
                "minimum_K",
                "maximum_K",
            ]
        )
        for i, b in enumerate(budgets, 1):
            month = BASELINE_MONTHS[i]
            duration = float(
                ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
                / np.timedelta64(1, "s")
            )
            assert b["month"] == str(month) and b["coupling_pieces"] == math.ceil(
                duration / (days * 86400)
            )
            dt = duration / b["coupling_pieces"]
            np.testing.assert_allclose(b["coupling_dt_seconds"], dt, rtol=1e-14)
            ss = [s for s in stages if s["month"] == str(month)]
            for index in range(1, b["coupling_pieces"] + 1):
                group = [s for s in ss if s["coupling_index"] == index]
                offset = (index - 1) * dt
                assert [s["operator"] for s in group] == ["A", "B", "A"]
                np.testing.assert_allclose(
                    [(s["dt_seconds"], s["physical_offset_seconds"]) for s in group],
                    [(dt / 2, offset), (dt, offset), (dt / 2, offset + dt / 2)],
                    rtol=1e-14,
                    atol=1e-8,
                )
                assert group[1]["temperature_quadrature"] == "reduced old/new average"
            for key in ENERGIES:
                np.testing.assert_allclose(
                    sum(s.get(key, 0.0) for s in ss), b[key], rtol=1e-13, atol=1e-5
                )
            for kind in ["A", "B"]:
                np.testing.assert_allclose(
                    sum(s["dt_seconds"] for s in ss if s["operator"] == kind),
                    duration,
                    rtol=1e-14,
                    atol=1e-8,
                )
            max_heat = max(max_heat, b["whole_step_relative_budget"])
            max_stage = max(max_stage, max(s["relative_budget_residual"] for s in ss))
            max_cfl = max(max_cfl, b["advection_max_absolute_face_CFL"])
            max_advective = max(max_advective, b["advection_relative_budget_residual"])
            for key, field in [
                ("atmospheric_forcing_J", forcing(context, h, i)),
                (
                    "ekman_mean_gradient_J",
                    np.nan_to_num(
                        item["baseline"].ekman_mean_gradient_forcing.values[i], nan=0
                    ),
                ),
            ]:
                exact = duration * np.sum(data["area"][active] * field[active])
                normal = max(
                    duration * np.sum(abs(data["area"][active] * field[active])), 1.0
                )
                max_source = max(max_source, abs(b[key] - exact) / normal)
    assert (
        max_heat <= 1e-8
        and max_stage <= 1e-10
        and max_physical <= 1e-6
        and max_relative <= 1e-10
        and max_cfl <= 0.25 + 1e-12
        and max_source <= 1e-12
    )
    timing = json.loads((out / "production_timing/summary.json").read_text())
    assert timing["all_repeats_bitwise_identical"]
    production_solves = 0
    for path in (out / "production_timing").glob("repeat_*.json"):
        record = json.loads(path.read_text())
        assert (
            record["performance"]["accepted"]
            and record["performance"]["bitwise_matches_scientific_states"]
        )
        assert record["performance"]["diagnostics"] is False
        production_solves += record["performance"]["implicit_solves"]
        for b in record["budgets"]:
            assert b["maximum_budget_residual_w_m2"] <= 1e-6
            assert b["solver_relative_residual"] <= 1e-10
            assert b["whole_step_relative_budget"] <= 1e-8
            assert b["advection_max_absolute_face_CFL"] <= 0.25 + 1e-12
    expected_production_solves = (
        2
        * settings(root)["performance"]["production_repeats"]
        * sum(
            math.ceil(28 / d) + math.ceil(31 / d)
            for d in [3.0, timing["candidate_days"]]
        )
    )
    assert production_solves == expected_production_solves and max_advective <= 1e-10
    decision = json.loads((out / "assessment/decision.json").read_text())
    if not decision["accuracy_passing_longer_days"]:
        assert not timing["confirmation_gate_passed"] and not any(
            (out / name).exists() for name in ["confirmation", "control"]
        )
    final = out / "provenance.json"
    if final.exists():
        verify_records(out, json.loads(final.read_text())["products"])
    return {
        "protected_original_files_unchanged": len(before),
        "new_screen_trajectories": 10,
        "three_day_instrumentation_repeats": 2,
        "instrumented_implicit_solves": solves,
        "production_implicit_solves": production_solves,
        "maximum_advective_relative_budget": max_advective,
        "maximum_physical_W_m2": max_physical,
        "maximum_physical_relative": max_relative,
        "maximum_monthly_heat_relative": max_heat,
        "maximum_stage_heat_relative": max_stage,
        "maximum_face_CFL": max_cfl,
        "maximum_independent_source_energy_relative": max_source,
        "catalogue_unchanged": True,
        "default_numerical_core_unchanged": True,
        "confirmation_gate_passed": timing["confirmation_gate_passed"],
    }
