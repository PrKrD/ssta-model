"""Small V01-G3 application-specific comparison, reusing V01-G/G2 kernels."""

import hashlib
import os
import shutil
import subprocess
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.targeted_convergence import cumulative
from ssta_model.baseline_sst import configuration
from ssta_model.boundary_consistency import code_records, gradient_magnitude, write_json
from ssta_model.data.prepare import checksum
from ssta_model.expanded_cnes_transport import runtime, settings, trajectory
from ssta_model.historical_transport import load_context, verify_records
from ssta_model.targeted_convergence import DESTINATION as G2
from ssta_model.targeted_convergence import OLD, compare, masks_for, read

DESTINATION = "runs/scientific_analysis/v01g3_zero_initialized_policy"
CONFIG = "configs/v01g3_zero_initialized_policy.toml"
CHANGED = {
    "src/ssta_model/core/higher_order_coupling.py",
    "src/ssta_model/expanded_cnes_transport.py",
    "src/ssta_model/targeted_convergence.py",
}


def policies(root):
    cfg = tomllib.loads((root / CONFIG).read_text())
    assert cfg["month"] == "1979-02" and cfg["reference_days"] == 0.125
    assert cfg["initialization"] == "zero_on_original_active_domain"
    assert {k: cfg[k] for k in ["rms_K", "p99_K", "maximum_K"]} == {
        "rms_K": 0.005,
        "p99_K": 0.01,
        "maximum_K": 0.05,
    }
    assert cfg["candidates"] == [
        {"id": i, "scheme": s, "maximum_days": d}
        for i, s, d in [
            ("A", "c2", 3.0),
            ("B", "a2", 3.0),
            ("C", "c2", 1.0),
            ("D", "a2", 1.0),
        ]
    ]
    return cfg


def snapshot(root):
    records = code_records(root)
    for name in [CONFIG, "experiments/verify_v01g3_zero_initialized_policy.py"]:
        records[name] = checksum(root / name)
    identity = hashlib.sha256(str(sorted(records.items())).encode()).hexdigest()
    dest = root / DESTINATION / "execution_sources" / identity
    if not dest.exists():
        dest.mkdir(parents=True)
        for name, digest in records.items():
            target = dest / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, target)
            assert checksum(target) == digest
        write_json(dest / "manifest.json", records)
    return str(dest.relative_to(root))


def prepare(root):
    out = root / DESTINATION
    cfg = policies(root)
    before = read(out / "preservation_before.json")
    verify_records(root, {k: v for k, v in before.items() if k not in CHANGED})
    verify_records(root, read(root / G2 / "provenance.json")["products"])
    context = load_context(root)
    items = runtime(root, context, settings(root))
    refs = {}
    for h, item in items.items():
        assert (
            item["circulation_selection"]
            == read(root / OLD / f"G3_{h}_1.0/execution.json")["source_selection"]
        )
        with xr.open_dataset(root / G2 / f"{h}_comparison_masks.nc") as saved:
            for name, mask in masks_for(root, item, h).items():
                np.testing.assert_array_equal(saved[name].values, mask)
        for name in [
            f"zero_{h}_0.125",
            f"zero_{h}_0.25",
            f"control_{h}_0.125_zero",
            f"control_{h}_0.25_zero",
        ]:
            path = root / G2 / name / "states.nc"
            with xr.open_dataset(path) as ds:
                assert ds.attrs[
                    "accepted"
                ] == 1 and ds.temperature_anomaly.dtype == np.dtype("f8")
                assert ds.elapsed_seconds.values[-1] == 28 * 86400
                np.testing.assert_array_equal(
                    ds.temperature_anomaly.values[0],
                    np.where(item["data"]["active"], 0.0, np.nan),
                )
            refs[str(path.relative_to(root))] = checksum(path)
    if not (out / "definition.json").exists():
        write_json(
            out / "definition.json",
            {
                "configuration": cfg,
                "configuration_sha256": checksum(root / CONFIG),
                "base_commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=root, text=True
                ).strip(),
                "physical_parameters": configuration(root)[1],
                "reused_inputs": refs,
                "source_snapshot": snapshot(root),
                "boundary": "Common existing eighth-day float64 control monthly endpoints; original physical-time linear interpolation over28days",
                "preserved_signed_gate": str(Path(G2) / "acceptance_gate.json"),
            },
        )
    return context, items


def run_case(root, context, item, h, policy, *, kind="fixed"):
    if any(
        os.environ.get(k) != "1" for k in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"]
    ):
        raise ValueError("Use declared single-thread settings")
    out = root / DESTINATION
    label = f"{policy['id']}_{h}_{kind}"
    boundary = root / G2 / f"control_{h}_0.125_zero/states.nc"
    if kind == "own":
        boundary = out / f"{policy['id']}_{h}_control/states.nc"
    snapshot(root)
    trajectory(
        root,
        context,
        item,
        h,
        "G3",
        policy["maximum_days"],
        control=kind == "control",
        destination=DESTINATION,
        evidence=root / OLD,
        boundary=None if kind == "control" else boundary,
        zero_initial=True,
        label=label,
        scheme=policy["scheme"],
    )
    return out / label


def comparison(root, item, h, left, right, name, *, destination=DESTINATION):
    report = compare(root, item, h, left, right, name, destination=destination)
    target = root / destination / f"{name}_physical.json"
    if target.exists():
        return report
    data = item["data"]
    masks = masks_for(root, item, h)
    rows = []
    with (
        xr.open_dataset(left / "states.nc") as a,
        xr.open_dataset(right / "states.nc") as b,
    ):
        av, bv = a.temperature_anomaly.values, b.temperature_anomaly.values
        for t in sorted({r["time_seconds"] for r in report["rows"]}):
            first = av[np.flatnonzero(a.elapsed_seconds.values == t)[0]]
            second = bv[np.flatnonzero(b.elapsed_seconds.values == t)[0]]
            ga, gb = gradient_magnitude(first, data), gradient_magnitude(second, data)
            budgets = cumulative(left, t), cumulative(right, t)
            regional = []
            for scope, mask in masks.items():
                if not mask.any():
                    continue
                volume = (data["area"] * data["H"])[mask]
                diff = (first - second)[mask]
                finite = mask & np.isfinite(ga) & np.isfinite(gb)
                regional.append(
                    {
                        "scope": scope,
                        "area_mean_difference_K": float(
                            np.average(diff, weights=data["area"][mask])
                        ),
                        "volume_mean_difference_K": float(
                            np.average(diff, weights=volume)
                        ),
                        "heat_content_difference_J": float(
                            1025 * 3990 * np.sum(volume * diff)
                        ),
                        "gradient_magnitude_difference_rms_K_100km": float(
                            1e5
                            * np.sqrt(
                                np.average(
                                    (ga[finite] - gb[finite]) ** 2,
                                    weights=data["area"][finite],
                                )
                            )
                        )
                        if finite.any()
                        else None,
                    }
                )
            rows.append(
                {
                    "time_seconds": t,
                    "left_process_J": budgets[0],
                    "right_process_J": budgets[1],
                    "difference_process_J": {
                        k: budgets[0][k] - budgets[1][k] for k in budgets[0]
                    },
                    "regional": regional,
                }
            )
    write_json(target, {"rows": rows})
    return report


def principal(root):
    context, items = prepare(root)
    for p in policies(root)["candidates"]:
        for h, item in items.items():
            folder = run_case(root, context, item, h, p)
            r = comparison(
                root,
                item,
                h,
                folder,
                root / G2 / f"zero_{h}_0.125",
                f"{p['id']}_{h}_comparison",
            )
            print(
                p["id"],
                h,
                "all-date accuracy",
                r["all_passed"],
                "failed rows",
                len(r["failures"]),
                flush=True,
            )


def diagnostics(folder):
    perf = read(folder / "performance.json")
    b = read(folder / "budget.json")
    stages = read(folder / "stages.json")
    solves = read(folder / "solves.json")
    adv = read(folder / "advection.json")
    mode = read(folder / "monitor.json")
    result = {
        "performance": perf,
        "budget": b,
        "max_physical_W_m2": max(r["physical_maximum_W_m2"] for r in solves),
        "max_physical_relative": max(
            r["physical_norm_relative_residual"] for r in solves
        ),
        "max_stage_relative_heat": max(r["relative_budget_residual"] for r in stages),
        "max_advection_relative_heat": max(
            (r["relative_budget_residual"] for r in adv), default=0.0
        ),
        "max_CFL": max((r["max_absolute_face_CFL"] for r in adv), default=0.0),
        "minimum_stage_K": min(r["minimum_K"] for r in mode),
        "maximum_stage_K": max(r["maximum_K"] for r in mode),
        "max_neighbour_contrast_K": max(
            r["neighbour_contrast_maximum_K"] for r in mode
        ),
        "max_gradient_K_100km": max(r["gradient_rms_K_100km"] for r in mode),
        "max_high_mode_K": max(abs(r["high_mode_projection_K"]) for r in mode),
    }
    assert (
        perf["accepted"]
        and result["max_physical_W_m2"] <= 1e-6
        and result["max_physical_relative"] <= 1e-10
    )
    assert (
        result["max_stage_relative_heat"] <= 1e-10
        and result["max_advection_relative_heat"] <= 1e-10
    )
    assert result["max_CFL"] <= 0.25 + 1e-12 and b["whole_step_relative_budget"] <= 1e-8
    execution = read(folder / "execution.json")
    if "implicit_method" in execution:
        expected = (
            "endpoint"
            if execution["implicit_method"] == "backward_euler"
            else "reduced old/new average"
        )
        assert all(
            r["temperature_quadrature"] == expected
            for r in stages
            if r["operator"] == "B"
        )
    q = read(folder / "physical_exchange_ledger.json")
    np.testing.assert_allclose(
        -q["export_J"]
        + q["import_J"]
        - q["down_A_J"]
        + q["split_quadrature_mismatch_J"],
        b["horizontal_advective_flux_J"]
        + b["advection_divergence_correction_J"]
        + b["obduction_damping_J"],
        rtol=1e-10,
        atol=1e5,
    )
    return result


def summary(root):
    out = root / DESTINATION
    rows = []
    for p in policies(root)["candidates"]:
        comparisons = [
            read(out / f"{p['id']}_{h}_comparison.json") for h in ["north", "south"]
        ]
        checks = [r for c in comparisons for r in c["rows"]]
        detail = {
            h: diagnostics(out / f"{p['id']}_{h}_fixed") for h in ["north", "south"]
        }
        rows.append(
            {
                "policy": p,
                "all_dates_passed": all(r["passed"] for r in checks),
                "worst": {
                    k: max(r[k] for r in checks)
                    for k in ["rms_K", "p99_K", "maximum_K"]
                },
                "day14": {
                    k: max(r[k] for r in checks if r["time_seconds"] == 14 * 86400)
                    for k in ["rms_K", "p99_K", "maximum_K"]
                },
                "day28": {
                    k: max(r[k] for r in checks if r["time_seconds"] == 28 * 86400)
                    for k in ["rms_K", "p99_K", "maximum_K"]
                },
                "failed_rows": [r for r in checks if not r["passed"]],
                "hemispheres": detail,
                "main_seconds": sum(
                    d["performance"]["integration_seconds_including_monitoring"]
                    for d in detail.values()
                ),
            }
        )
    return rows


def own_control(root):
    context, items = prepare(root)
    out = root / DESTINATION
    review = read(out / "ringing_review.json")
    rows = summary(root)
    passing = [
        r
        for r in rows
        if r["all_dates_passed"]
        and review[r["policy"]["id"]]["no_material_unexplained_ringing"]
    ]
    if not passing:
        write_json(
            out / "own_control_confirmation.json",
            {
                "selected": None,
                "passed": False,
                "reason": "No longer policy passes; retain G2 quarter-day CN/ABA",
            },
        )
        return
    choice = min(passing, key=lambda r: r["main_seconds"])["policy"]
    results = []
    for h, item in items.items():
        run_case(root, context, item, h, choice, kind="control")
        folder = run_case(root, context, item, h, choice, kind="own")
        total = comparison(
            root,
            item,
            h,
            folder,
            root / G2 / f"zero_{h}_0.125",
            f"selected_{h}_comparison",
        )
        boundary = comparison(
            root,
            item,
            h,
            folder,
            out / f"{choice['id']}_{h}_fixed",
            f"selected_{h}_boundary_effect",
        )
        results.append(
            {
                "hemisphere": h,
                "passed": total["all_passed"],
                "boundary_effect_passed": boundary["all_passed"],
            }
        )
        print("Own-control", choice["id"], h, total["all_passed"], flush=True)
    write_json(
        out / "own_control_confirmation.json",
        {
            "selected": choice,
            "passed": all(r["passed"] for r in results),
            "rows": results,
        },
    )


def verify(root):
    out = root / DESTINATION
    before = read(out / "preservation_before.json")
    verify_records(root, {k: v for k, v in before.items() if k not in CHANGED})
    verify_records(root, read(root / G2 / "provenance.json")["products"])
    verify_records(root, read(out / "definition.json")["reused_inputs"])
    for p in (out / "execution_sources").glob("*/manifest.json"):
        verify_records(p.parent, read(p))
    if (out / "provenance.json").exists():
        manifest = read(out / "provenance.json")
        verify_records(root, manifest["products"])
        assert code_records(root) == manifest["final_code_sha256"]
        verify_records(root, manifest["publication_sources"])
    for folder in out.iterdir():
        if not (folder / "execution.json").exists():
            continue
        diagnostics(folder)
        ex = read(folder / "execution.json")
        if ex["prescribed_control"]:
            c = ex["prescribed_control"]
            assert checksum(Path(c["path"])) == c["sha256"]
        h = "north" if "_north_" in folder.name else "south"
        with (
            xr.open_dataset(folder / "states.nc") as ds,
            xr.open_dataset(root / G2 / f"zero_{h}_0.125/states.nc") as ref,
        ):
            active = np.isfinite(ref.temperature_anomaly.values[0])
            assert (
                ds.temperature_anomaly.dtype == np.dtype("f8")
                and ds.elapsed_seconds.values[-1] == 28 * 86400
            )
            np.testing.assert_array_equal(
                ds.temperature_anomaly.values[0], ref.temperature_anomaly.values[0]
            )
            assert (
                np.isfinite(ds.temperature_anomaly.values[:, active]).all()
                and np.isnan(ds.temperature_anomaly.values[:, ~active]).all()
            )
    return {
        "unchanged_protected_files": len(before) - len(CHANGED),
        "declared_source_changes": {
            k: {"original": before[k], "current": checksum(root / k)} for k in CHANGED
        },
        "previous_decisions_and_products_unchanged": True,
    }
