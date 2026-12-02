"""Bounded V01-G2 orchestration using the original V01-G solver and estimators."""

import json
import os
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.expanded_cnes_transport import comparison, scopes
from ssta_model.analysis.higher_order_coupling import roughness
from ssta_model.analysis.transport_verification import content
from ssta_model.boundary_consistency import code_records, gradient_magnitude, write_json
from ssta_model.data.prepare import checksum
from ssta_model.expanded_cnes_transport import DESTINATION as OLD
from ssta_model.expanded_cnes_transport import runtime, settings, trajectory
from ssta_model.historical_transport import load_context, verify_records

DESTINATION = "runs/scientific_analysis/v01g2_targeted_convergence"
CONFIG = "configs/v01g2_targeted_convergence.toml"
CRITERIA = {"rms_K": 0.005, "p99_K": 0.01, "maximum_K": 0.05}
CHANGED = {
    "src/ssta_model/core/higher_order_coupling.py",
    "src/ssta_model/expanded_cnes_transport.py",
}


def read(path):
    return json.loads(Path(path).read_text())


def setup(root):
    out = root / DESTINATION
    old_products = read(root / OLD / "provenance.json")["products"]
    verify_records(root, old_products)
    before = read(out / "preservation_before.json")
    verify_records(root, {k: v for k, v in before.items() if k not in CHANGED})
    if not (out / "definition.json").exists():
        cfg = tomllib.loads((root / CONFIG).read_text())
        assert cfg["month"] == "1979-02" and cfg["early_stop_days"] == 3
        assert cfg["quarter_days"] == 0.25 and cfg["conditional_eighth_days"] == 0.125
        assert cfg["initial_evidence"] == OLD
        assert {k: cfg[k] for k in CRITERIA} == CRITERIA
        write_json(
            out / "definition.json",
            {
                "configuration": cfg,
                "configuration_sha256": checksum(root / CONFIG),
                "base_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=root, text=True
                ).strip(),
                "code_sha256": code_records(root),
                "authorized_source_changes": {
                    k: {
                        "original_sha256": before[k],
                        "current_sha256": checksum(root / k),
                    }
                    for k in CHANGED
                },
                "old_execution_evidence": "Unmodified; original execution fingerprints describe original source, not this opt-in endpoint extension",
            },
        )
    context = load_context(root)
    items = runtime(root, context, settings(root))
    for h, item in items.items():
        original = read(root / OLD / f"G3_{h}_1.0/execution.json")
        assert item["circulation_selection"] == original["source_selection"]
    return out, context, items


def run_case(
    root,
    context,
    items,
    case,
    h,
    days,
    *,
    stop=None,
    boundary=None,
    zero=False,
    suffix="",
    resume=None,
):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread environment")
    label = f"{case}_{h}_{days}{suffix}"
    trajectory(
        root,
        context,
        items[h],
        h,
        "G3" if case in {"zero", "control"} else case,
        days,
        control=case == "control",
        destination=DESTINATION,
        evidence=root / OLD,
        boundary=boundary,
        stop_seconds=stop,
        resume=resume,
        zero_initial=zero,
        label=label,
    )
    return root / DESTINATION / label


def masks_for(root, item, h):
    with xr.open_dataset(root / OLD / f"{h}_initial.nc") as ds:
        initial = ds.temperature_anomaly.values
    return scopes(item, initial, read(root / OLD / f"{h}_locations.json"))


def compare(root, item, h, left, right, name, *, until=None, destination=DESTINATION):
    """Every exact shared completed endpoint, excluding initialization."""
    target = root / destination / f"{name}.json"
    if target.exists():
        return read(target)
    masks = masks_for(root, item, h)
    rows, diagnostics = [], []
    with (
        xr.open_dataset(left / "states.nc") as a,
        xr.open_dataset(right / "states.nc") as b,
    ):
        assert a.attrs["accepted"] == b.attrs["accepted"] == 1
        assert (
            a.temperature_anomaly.dtype == b.temperature_anomaly.dtype == np.dtype("f8")
        )
        np.testing.assert_array_equal(
            a.temperature_anomaly.values[0], b.temperature_anomaly.values[0]
        )
        times = np.intersect1d(a.elapsed_seconds.values, b.elapsed_seconds.values)
        times = times[times > 0]
        if until is not None:
            times = times[times <= until]
        assert times.size
        for t in times:
            av = a.temperature_anomaly.values[
                np.flatnonzero(a.elapsed_seconds.values == t)[0]
            ]
            bv = b.temperature_anomaly.values[
                np.flatnonzero(b.elapsed_seconds.values == t)[0]
            ]
            rows.extend(
                comparison(av[None], bv[None], item["data"], masks, [t], CRITERIA)
            )
            grad = gradient_magnitude(av - bv, item["data"])
            diagnostics.append(
                {
                    "time_seconds": float(t),
                    "left_content": content(av, item["data"]),
                    "right_content": content(bv, item["data"]),
                    "difference_roughness": roughness(av - bv, item),
                    "gradient_difference_rms_K_100km": float(
                        1e5 * np.sqrt(np.nanmean(grad**2))
                    ),
                    "locations": [
                        {
                            "name": loc["name"],
                            "left_K": float(av[loc["row"], loc["column"]]),
                            "right_K": float(bv[loc["row"], loc["column"]]),
                        }
                        for loc in read(root / OLD / f"{h}_locations.json")
                    ],
                }
            )
    result = {
        "left": str(left),
        "right": str(right),
        "left_sha256": checksum(left / "states.nc"),
        "right_sha256": checksum(right / "states.nc"),
        "hemisphere": h,
        "criteria": CRITERIA,
        "all_passed": all(r["passed"] for r in rows),
        "rows": rows,
        "failures": [r for r in rows if not r["passed"]],
        "diagnostics": diagnostics,
    }
    write_json(target, result)
    return result


def early(root, *, eighth=False):
    out, context, items = setup(root)
    if eighth:
        assert (out / "conditional_eighth_reason.json").exists()
        assert (out / "early_half_quarter.json").exists()
    days = 0.125 if eighth else 0.25
    boundary = root / OLD / "G3_control_north_0.5/states.nc"
    folder = run_case(
        root,
        context,
        items,
        "G3",
        "north",
        days,
        stop=3 * 86400,
        boundary=boundary,
        suffix="_early",
    )
    half = root / OLD / "G3_north_0.5"
    quarter = out / "G3_north_0.25_early"
    report = compare(
        root,
        items["north"],
        "north",
        half,
        folder,
        "early_half_eighth" if eighth else "early_half_quarter",
        until=3 * 86400,
    )
    if eighth:
        compare(
            root,
            items["north"],
            "north",
            quarter,
            folder,
            "early_quarter_eighth",
            until=3 * 86400,
        )
    print(
        "Early",
        days,
        "passed",
        report["all_passed"],
        "failures",
        report["failures"],
        flush=True,
    )
    return report


def complete_early(root, context, items, days, boundary):
    """Continue accepted day-three state on the unchanged February clock."""
    out = root / DESTINATION
    early_folder = out / f"G3_north_{days}_early"
    tail = run_case(
        root,
        context,
        items,
        "G3",
        "north",
        days,
        boundary=boundary,
        suffix="_tail",
        resume=early_folder / "states.nc",
    )
    merged = out / f"G3_north_{days}_complete"
    if not merged.exists():
        merged.mkdir()
        with (
            xr.open_dataset(early_folder / "states.nc") as a,
            xr.open_dataset(tail / "states.nc") as b,
        ):
            np.testing.assert_array_equal(
                a.temperature_anomaly.values[-1], b.temperature_anomaly.values[0]
            )
            ds = xr.concat([a, b.isel(time=slice(1, None))], dim="time")
            ds.attrs.update(
                assembly="Exact saved early states plus continuation, no repeated early integration"
            )
            ds.to_netcdf(
                merged / "states.nc",
                encoding={"temperature_anomaly": {"zlib": True, "complevel": 4}},
            )
        write_json(
            merged / "assembly.json",
            {
                "parts": [str(early_folder), str(tail)],
                "fingerprints": {
                    str(p / "states.nc"): checksum(p / "states.nc")
                    for p in [early_folder, tail]
                },
            },
        )
    return merged


def confirmation(root):
    out, context, items = setup(root)
    assert read(out / "early_quarter_eighth.json")["all_passed"]
    # Half/eighth fails; quarter is supported by the finer eighth-day comparison.
    assert not read(out / "early_half_eighth.json")["all_passed"]
    results = []
    for case, h in [("G3", "north"), ("G3", "south"), ("G2", "north"), ("G2", "south")]:
        boundary = (
            root / OLD / f"G3_control_{h}_{0.5 if h == 'north' else 1.0}/states.nc"
            if case == "G3"
            else None
        )
        pair = []
        for days in [0.25, 0.125]:
            if case == "G3" and h == "north":
                pair.append(complete_early(root, context, items, days, boundary))
            else:
                pair.append(
                    run_case(
                        root,
                        context,
                        items,
                        case,
                        h,
                        days,
                        boundary=boundary,
                        suffix="_fixed",
                    )
                )
        result = compare(root, items[h], h, *pair, f"confirmation_{case}_{h}")
        results.append(
            {"comparison": f"confirmation_{case}_{h}", "passed": result["all_passed"]}
        )
        print(
            case,
            h,
            "fixed-boundary confirmation",
            result["all_passed"],
            result["failures"],
            flush=True,
        )
        if not result["all_passed"]:
            write_json(
                out / "confirmation_summary.json",
                {"passed": False, "completed": results, "stopped_on_failure": True},
            )
            return False
        if case == "G3":
            control = run_case(
                root, context, items, "control", h, 0.25, suffix="_signed"
            )
            own = run_case(
                root,
                context,
                items,
                "G3",
                h,
                0.25,
                boundary=control / "states.nc",
                suffix="_own",
            )
            effect = compare(root, items[h], h, own, pair[0], f"boundary_effect_{h}")
            total = compare(
                root, items[h], h, own, pair[1], f"production_confirmation_{h}"
            )
            results.append(
                {
                    "comparison": f"production_confirmation_{h}",
                    "passed": total["all_passed"],
                    "boundary_only_passed": effect["all_passed"],
                }
            )
            if not total["all_passed"] or not effect["all_passed"]:
                write_json(
                    out / "confirmation_summary.json",
                    {"passed": False, "completed": results, "stopped_on_failure": True},
                )
                return False
    write_json(
        out / "confirmation_summary.json",
        {"passed": True, "completed": results, "stopped_on_failure": False},
    )
    return True


def zero_confirmation(root):
    out, context, items = setup(root)
    assert read(out / "confirmation_summary.json")["passed"]
    results = []
    for h in ["north", "south"]:
        pair = []
        for days in [0.25, 0.125]:
            control = run_case(
                root, context, items, "control", h, days, zero=True, suffix="_zero"
            )
            pair.append(
                run_case(
                    root,
                    context,
                    items,
                    "zero",
                    h,
                    days,
                    zero=True,
                    boundary=control / "states.nc",
                )
            )
        r = compare(root, items[h], h, *pair, f"zero_confirmation_{h}")
        results.append({"hemisphere": h, "passed": r["all_passed"]})
        print("Zero", h, r["all_passed"], r["failures"], flush=True)
        if not r["all_passed"]:
            break
    write_json(
        out / "zero_summary.json",
        {
            "passed": len(results) == 2 and all(r["passed"] for r in results),
            "completed": results,
        },
    )
