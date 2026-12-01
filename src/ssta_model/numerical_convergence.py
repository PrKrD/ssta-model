"""N01 bounded original-baseline investigation, independent of the API/viewer."""

import json
import resource
import tomllib
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.transport_tendencies import write_csv
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import (
    code_records,
    write_json,
)
from ssta_model.boundary_consistency import (
    verify as verify_s05,
)
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import load_context, verify_records

DESTINATION = "runs/scientific_analysis/n01_numerical_convergence"
CONFIG = "configs/n01_numerical_convergence.toml"
S01 = "runs/scientific_analysis/s01_transport_tendencies"
S05 = "runs/scientific_analysis/s05_boundary_consistency"


def config(root):
    return tomllib.loads((Path(root) / CONFIG).read_text())


def prepare(root):
    root = Path(root)
    output = root / DESTINATION
    if output.exists():
        raise FileExistsError("N01 definition exists; verify instead of overwriting")
    print("Verifying baseline, Paint Drops and S01–S05", flush=True)
    verify_s05(root)
    before = json.loads((root / S05 / "preservation_before.json").read_text())
    before.update(
        {
            str(p.relative_to(root)): checksum(p)
            for p in (root / S05).rglob("*")
            if p.is_file()
        }
    )
    context = load_context(root)
    original = json.loads((root / S01 / "provenance.json").read_text())
    before.update(original["sources"])
    cache = context["cache"]
    manifest = json.loads((cache / "manifest.json").read_text())
    before.update(
        {
            str((cache / p).relative_to(root)): digest
            for p, digest in manifest["products"].items()
        }
    )
    before[str((cache / "manifest.json").relative_to(root))] = checksum(
        cache / "manifest.json"
    )
    numerator = np.zeros(60)
    denominator = 0.0
    for h in ["north", "south"]:
        with xr.open_dataset(root / S01 / f"{h}_diagnostics.nc") as ds:
            value = ds.model_tendency.sel(process="advection").values
            area = ds.area.values
            numerator += np.sum(value**2 * area[None], axis=1)
            denominator += area.sum()
    scores = np.sqrt(numerator / denominator)
    rows = []
    # Saved index i precedes first=i+1. Exclude any overlap of the two-month windows.
    candidates = []
    for i in range(1, 59):
        first = i + 1
        eligible = not ({first, first + 1} & {1, 2, 51, 52})
        rows.append(
            {
                "saved_state_index": i,
                "saved_month": str(BASELINE_MONTHS[i]),
                "first_index": first,
                "first_month": str(BASELINE_MONTHS[first]),
                "rms_baseline_advection_K_s": float(scores[i - 1]),
                "eligible": eligible,
            }
        )
        if eligible:
            candidates.append((scores[i - 1], first))
    _, third = max(candidates)
    output.mkdir(parents=True, exist_ok=False)
    write_json(output / "preservation_before.json", before)
    write_csv(output / "window_selection.csv", rows)
    p = configuration(root)[1]
    write_json(
        output / "definition.json",
        {
            "configuration": config(root),
            "baseline_parameters": p,
            "window_first_indices": [1, 51, third],
            "third_first_month": str(BASELINE_MONTHS[third]),
            "selection": "Largest pre-window area-weighted baseline prognostic-advection RMS; all scores saved before timestep experiments",
            "configuration_sha256": checksum(root / CONFIG),
            "catalogue_sha256": checksum(root / "configs/pinned_experiments.toml"),
            "code_sha256": code_records(root),
            "S05_provenance_sha256": checksum(root / S05 / "provenance.json"),
            "control": "Original float64 baseline control held fixed across principal policies",
        },
    )
    print(
        "Predeclared windows:",
        [(i, str(BASELINE_MONTHS[i])) for i in [1, 51, third]],
        flush=True,
    )
    return context


class SolverSink:
    """Small scalar record per implicit solve, including the rejected solve."""

    def __init__(self, item, label):
        self.item = item
        self.label = label
        self.records = []
        self.month = None
        self.month_step = 0

    def begin_month(self, month):
        self.month = str(month)
        self.month_step = 0

    def __call__(self, record):
        self.month_step += 1
        y, x = np.unravel_index(
            record["representative_native_index"], self.item["grid"].shape
        )
        self.records.append(
            {
                **record,
                "experiment": self.label,
                "month": self.month,
                "coupling_step": self.month_step,
                "latitude": float(self.item["data"]["latitude"][y]),
                "longitude": float(self.item["data"]["longitude"][x]),
            }
        )


def stepper(item, parameters, rtol, sink, *, control=False):
    rate = (
        None
        if control
        else np.where(item["exchange"]["supported"], item["exchange"]["lambda"], 0.0)
    )
    s = diffusion_stepper(
        item["geometry"],
        item["data"],
        parameters["gamma_w_m2_k"],
        parameters["kappa_m2_s"],
        rate,
    )
    # Explicit opt-in N01 settings. The shared factory/API defaults are untouched.
    s.rtol = rtol
    s.diagnostics = sink
    return s


def forcing(context, h, i):
    item = context["hemispheres"][h]
    return np.einsum(
        "k,kij->ij", context["history"][h + "_pcs"][i], item["data"]["beta"]
    )


def solver_audit(root):
    root = Path(root)
    output = root / DESTINATION
    definition = json.loads((output / "definition.json").read_text())
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N01 criteria changed")
    folder = output / "solver_audit"
    folder.mkdir(exist_ok=False)
    context = load_context(root)
    p = configuration(root)[1]
    cfg = config(root)
    rows = []
    events = []
    for h, item in context["hemispheres"].items():
        use = item["data"]["active"]
        area = item["data"]["area"][use]
        for first in definition["window_first_indices"]:
            initial = item["baseline"].sst_anomaly.values[first - 1]
            q = forcing(context, h, first)
            heat = item["baseline"].ekman_mean_gradient_forcing.values[first]
            q = q + np.where(np.isfinite(heat), heat, 0)
            month = BASELINE_MONTHS[first]
            seconds = float(
                ((month + 1).astype("datetime64[s]") - month.astype("datetime64[s]"))
                / np.timedelta64(1, "s")
            )
            for days in cfg["experiment"]["coupling_days"]:
                dt = seconds / np.ceil(seconds / (days * 86400))
                results = []
                for rtol in cfg["experiment"]["solver_audit_rtol"]:
                    label = f"{h}_{month}_{days}_{rtol}"
                    sink = SolverSink(item, label)
                    sink.begin_month(month)
                    s = stepper(item, p, rtol, sink)
                    try:
                        result, _ = s.step(initial, q, dt)
                    except RuntimeError as error:
                        results.append((rtol, None))
                        events.extend(sink.records)
                        rows.append(
                            {
                                "case": label,
                                "hemisphere": h,
                                "month": str(month),
                                "days": days,
                                "rtol": rtol,
                                "accepted": False,
                                "error": str(error),
                                "maximum_temperature_difference_from_tight_K": None,
                                "rms_temperature_difference_from_tight_K": None,
                            }
                        )
                        continue
                    results.append((rtol, result))
                    events.extend(sink.records)
                    rows.append(
                        {
                            "case": label,
                            "hemisphere": h,
                            "month": str(month),
                            "days": days,
                            "rtol": rtol,
                            "accepted": True,
                            "error": None,
                            "maximum_temperature_difference_from_tight_K": None,
                            "rms_temperature_difference_from_tight_K": None,
                        }
                    )
                tight = results[-1][1]
                for (rtol, result), row in zip(results, rows[-len(results) :]):
                    if result is not None and tight is not None:
                        d = result[use] - tight[use]
                        row["maximum_temperature_difference_from_tight_K"] = float(
                            abs(d).max()
                        )
                        row["rms_temperature_difference_from_tight_K"] = float(
                            np.sqrt(np.average(d * d, weights=area))
                        )
                print("Solver audit", h, str(month), days, "days", flush=True)
    write_csv(folder / "comparisons.csv", rows)
    write_json(folder / "solves.json", events)
    tight_rows = [r for r in rows if r["rtol"] == cfg["experiment"]["temporal_rtol"]]
    accepted = all(r["accepted"] for r in tight_rows) and all(
        r["maximum_temperature_difference_from_tight_K"] is None
        or r["maximum_temperature_difference_from_tight_K"]
        <= cfg["acceptance"]["solver_temperature_difference_K"]
        for r in rows
    )
    write_json(
        folder / "provenance.json",
        {
            "temporal_solver_policy_accepted": accepted,
            "code_sha256": code_records(root),
            "products": {p.name: checksum(p) for p in folder.iterdir() if p.is_file()},
        },
    )
    print("Temporal solver policy accepted:", accepted, flush=True)


def integrate_window(
    context, p, h, first, days, rtol, label, *, control=False, boundaries=None
):
    item = context["hemispheres"][h]
    data = item["data"]
    sink = SolverSink(item, label)
    s = stepper(item, p, rtol, sink, control=control)
    source = (
        item["baseline"].control_boundary if control else item["baseline"].sst_anomaly
    )
    state = source.values[first - 1].copy()
    states = [state.copy()]
    budgets = []
    adv = []
    before = perf_counter()
    try:
        for i in range(first, first + 2):
            sink.begin_month(BASELINE_MONTHS[i])
            previous = (
                item["baseline"].control_boundary.values[i - 1]
                if boundaries is None
                else boundaries[i - first]
            )
            following = (
                item["baseline"].control_boundary.values[i]
                if boundaries is None
                else boundaries[i - first + 1]
            )
            state, budget = advance_month(
                data,
                s,
                None if control else item["grid"],
                state,
                forcing(context, h, i),
                BASELINE_MONTHS[i],
                p["gamma_w_m2_k"],
                previous,
                following,
                max_days=days,
                ekman_mean_gradient=item["baseline"].ekman_mean_gradient_forcing.values[
                    i
                ],
                paired_exchange=None if control else item["exchange"],
                advection_diagnostics=adv.append,
            )
            budget["month"] = str(BASELINE_MONTHS[i])
            budgets.append(budget)
            states.append(state.copy())
    except RuntimeError as error:
        return (
            None,
            budgets,
            sink.records,
            {
                "error": str(error),
                "label": label,
                "accepted": False,
                "wall_seconds": perf_counter() - before,
            },
        )
    elapsed = perf_counter() - before
    performance = {
        "label": label,
        "accepted": True,
        "wall_seconds": elapsed,
        "implicit_seconds": sum(v["wall_seconds"] for v in sink.records),
        "diagnostics_seconds": sum(v["diagnostics_seconds"] for v in sink.records),
        "advection_seconds": sum(v["wall_seconds"] for v in adv),
        "coupling_steps": len(sink.records),
        "advection_substeps": sum(v["substeps"] for v in adv),
        "mean_cg_iterations": float(np.mean([v["iterations"] for v in sink.records])),
        "maximum_cg_iterations": max(v["iterations"] for v in sink.records),
        "failed_solves": sum(v["rejected"] for v in sink.records),
        "retries": 0,
        "process_peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    return np.array(states), budgets, sink.records, performance


def save_case(folder, context, p, h, first, days, rtol, label, **kwargs):
    state, budgets, solves, performance = integrate_window(
        context, p, h, first, days, rtol, label, **kwargs
    )
    write_json(folder / f"{label}_solves.json", solves)
    write_json(folder / f"{label}_performance.json", performance)
    write_json(folder / f"{label}_budgets.json", budgets)
    if state is not None:
        data = context["hemispheres"][h]["data"]
        resolved = {
            **p,
            "mode": "n01_bounded",
            "start_month": str(BASELINE_MONTHS[first - 1]),
            "first_integrated_month": str(BASELINE_MONTHS[first]),
            "end_month": str(BASELINE_MONTHS[first + 1]),
            "states": 3,
            "max_coupling_days": days,
            "cg_rtol": rtol,
            "advection": not kwargs.get("control", False),
            "obduction": not kwargs.get("control", False),
            "boundary": "refined matched control"
            if kwargs.get("boundaries") is not None
            else "original saved float64 matched control, fixed across policies",
        }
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
                "maximum_coupling_days": days,
                "cg_rtol": rtol,
                "parameters_json": json.dumps(resolved),
                "label": label,
                "interpretation": "Bounded warm start from original baseline; no full refined trajectory",
            },
        )
        ds.sst_anomaly.attrs["units"] = "K"
        ds.to_netcdf(
            folder / f"{label}.nc",
            encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
        )
    print(label, performance["accepted"], performance["wall_seconds"], flush=True)
    return state, performance


def run(root):
    root = Path(root)
    output = root / DESTINATION
    definition = json.loads((output / "definition.json").read_text())
    if checksum(root / CONFIG) != definition["configuration_sha256"]:
        raise ValueError("N01 numerical definition changed")
    report = json.loads((output / "solver_audit/provenance.json").read_text())
    verify_records(output / "solver_audit", report["products"])
    if not report["temporal_solver_policy_accepted"]:
        raise ValueError("N01 solver accuracy policy not accepted; no temporal runs")
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    folder = output / "trajectories"
    folder.mkdir(exist_ok=False)
    write_json(
        folder / "execution.json",
        {
            "code_sha256": code_records(root),
            "configuration_sha256": checksum(root / CONFIG),
            "solver_audit_sha256": checksum(output / "solver_audit/provenance.json"),
        },
    )
    context = load_context(root)
    p = configuration(root)[1]
    cfg = config(root)
    rtol = cfg["experiment"]["temporal_rtol"]
    for h, item in context["hemispheres"].items():
        for first in definition["window_first_indices"]:
            for days in cfg["experiment"]["coupling_days"]:
                label = f"main_{h}_{first}_{days}"
                save_case(folder, context, p, h, first, days, rtol, label)
        # One default-tolerance reproduction distinguishes opt-in solver error.
        state, perf = save_case(
            folder, context, p, h, 1, 3.0, 1e-12, f"default_{h}_1_3.0"
        )
        if state is not None:
            np.testing.assert_array_equal(
                state, item["baseline"].sst_anomaly.values[:3]
            )
        controls = {}
        for days in cfg["control"]["coupling_days"]:
            state, perf = save_case(
                folder,
                context,
                p,
                h,
                1,
                days,
                rtol,
                f"control_{h}_1_{days}",
                control=True,
            )
            controls[days] = state
        days = cfg["control"]["end_to_end_days"]
        if controls[days] is not None:
            save_case(
                folder,
                context,
                p,
                h,
                1,
                days,
                rtol,
                f"end_to_end_{h}_1_{days}",
                boundaries=controls[days],
            )
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    write_json(
        output / "execution_provenance.json",
        {
            "code_sha256": code_records(root),
            "products": {
                str(p.relative_to(folder)): checksum(p)
                for p in folder.iterdir()
                if p.is_file()
            },
        },
    )


def verify(root):
    root = Path(root)
    output = root / DESTINATION
    before = json.loads((output / "preservation_before.json").read_text())
    verify_records(root, before)
    # An unchanged stopped S05 tree establishes that N01 did not add S05 results.
    recorded_s05 = {name for name in before if name.startswith(S05 + "/")}
    if recorded_s05:
        actual_s05 = {
            str(p.relative_to(root)) for p in (root / S05).rglob("*") if p.is_file()
        }
        if actual_s05 != recorded_s05:
            raise ValueError("Stopped S05 product inventory changed")
    catalogue = output / "catalogue_preservation.json"
    catalogue_modified = None
    if catalogue.exists():
        expected = json.loads(catalogue.read_text())["original_sha256"]
        catalogue_modified = (
            checksum(root / "configs/pinned_experiments.toml") != expected
        )
        if catalogue_modified:
            raise ValueError("N01 changed the permanent viewer catalogue")
    for folder, filename in [
        (output / "solver_audit", "provenance.json"),
        (output / "diagnostics", "provenance.json"),
        (output / "assessment", "provenance.json"),
        (output / "presentation", "provenance.json"),
        (output, "provenance.json"),
    ]:
        path = folder / filename
        if path.exists():
            verify_records(folder, json.loads(path.read_text())["products"])
    if (output / "execution_provenance.json").exists():
        verify_records(
            output / "trajectories",
            json.loads((output / "execution_provenance.json").read_text())["products"],
        )
        from ssta_model.analysis.numerical_convergence import validate_case

        context = load_context(root)
        definition = json.loads((output / "definition.json").read_text())
        maximum_reproduction = 0.0
        for h, item in context["hemispheres"].items():
            folder = output / "trajectories"
            for first in definition["window_first_indices"]:
                for days in [3.0, 1.0, 0.5, 0.25]:
                    validate_case(folder, f"main_{h}_{first}_{days}", item, first)
                with xr.open_dataset(folder / f"main_{h}_{first}_3.0.nc") as ds:
                    original = item["baseline"].sst_anomaly.values[
                        first - 1 : first + 2
                    ]
                    difference = float(np.nanmax(abs(ds.sst_anomaly.values - original)))
                    maximum_reproduction = max(maximum_reproduction, difference)
                    if (
                        difference
                        > definition["configuration"]["acceptance"][
                            "solver_temperature_difference_K"
                        ]
                    ):
                        raise ValueError(
                            "Instrumented three-day trajectory differs materially from original baseline"
                        )
            for days in [3.0, 1.0, 0.5, 0.25]:
                validate_case(folder, f"control_{h}_1_{days}", item, 1)
            for role, days in [("default", 3.0), ("end_to_end", 0.25)]:
                validate_case(folder, f"{role}_{h}_1_{days}", item, 1)
            with xr.open_dataset(folder / f"default_{h}_1_3.0.nc") as ds:
                np.testing.assert_array_equal(
                    ds.sst_anomaly.values, item["baseline"].sst_anomaly.values[:3]
                )
    else:
        maximum_reproduction = None
    return {
        "protected_files_unchanged": len(before),
        "catalogue_modified": catalogue_modified,
        "S05_resumed": False,
        "instrumented_three_day_maximum_difference_from_original_K": maximum_reproduction,
    }
