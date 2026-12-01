"""S05 verified historical inflow substitution and bounded numerical gate.

No new source preparation, circulation, prognostic boundary convention or viewer
assets. Existing experiments are read-only references, never integration targets.
"""

import csv
import json
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from ssta_model.analysis.blended_advection import percentile
from ssta_model.analysis.historical_transport import REGION_NAMES, region_cells
from ssta_model.analysis.historical_transport_audit import (
    DESTINATION as S03,
)
from ssta_model.analysis.historical_transport_audit import (
    duration_seconds,
    face_decomposition,
    historical_grid,
    preservation,
    source_statistics,
)
from ssta_model.analysis.transport_tendencies import snapshot, weighted, write_csv
from ssta_model.blended_advection import settings as blend_settings
from ssta_model.data.blended_advection_display import verify as verify_s04
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_history import BASELINE_MONTHS
from ssta_model.historical_transport import integrate, load_context, verify_records

DESTINATION = "runs/scientific_analysis/s05_boundary_consistency"
CONFIG = "configs/s05_boundary_consistency.toml"
ANALYSES = [
    "s01_transport_tendencies",
    "s02_historical_transport",
    "s03_historical_transport_audit",
    "s04_blended_advection",
]


def write_json(path, value):
    """Never overwrite execution evidence, including failed or partial records."""
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def code_records(root):
    return {
        str(p.relative_to(root)): checksum(p)
        for p in (root / "src/ssta_model").rglob("*.py")
    }


def protected_records(root):
    records = preservation(root)
    for name in ANALYSES:
        folder = root / "runs/scientific_analysis" / name
        provenance = folder / "provenance.json"
        products = json.loads(provenance.read_text())["products"]
        verify_records(folder, products)
        records[str(provenance.relative_to(root))] = checksum(provenance)
        records.update(
            {
                str((folder / p).relative_to(root)): digest
                for p, digest in products.items()
            }
        )
    return records


def historical_boundary(grid, field):
    """S03 face average, requiring actual historical values on both sides."""
    flat = np.asarray(field).ravel()
    result = 0.5 * (
        flat[grid.native_left[grid.open]] + flat[grid.native_right[grid.open]]
    )
    missing = ~np.isfinite(result)
    if missing.any():
        raise ValueError(
            f"Missing historical boundary: {missing.sum()} open faces, "
            f"{np.count_nonzero(missing & (grid.outward < 0))} inflow faces"
        )
    return result


def verify(root):
    """Read-only support and integrity checks; a failed numerical gate stays failed."""
    root = Path(root)
    output = root / DESTINATION
    before = json.loads((output / "preservation_before.json").read_text())
    verify_records(root, before)
    verify_s04(root)
    report = json.loads((output / "source_provenance.json").read_text())
    verify_records(output, report["products"])
    pre = json.loads((output / "preflight.json").read_text())
    verify_records(output / pre["directory"], pre["products"])
    for h in ["north", "south"]:
        with (
            xr.open_dataset(output / f"{h}_sources.nc") as ds,
            xr.open_dataset(root / S03 / f"{h}_audit.nc") as original,
        ):
            for key in [
                "time",
                "month",
                "native_index",
                "latitude",
                "longitude",
                "H",
                "area",
                "interior",
            ]:
                np.testing.assert_array_equal(ds[key], original[key])
            for name in [
                "original",
                "corrected",
                "correction",
                "corrected_direct_inflow",
            ]:
                if (
                    ds[name].dtype != np.dtype("f8")
                    or ds[name].attrs["units"] != "K s-1"
                    or not np.isfinite(ds[name]).all()
                ):
                    raise ValueError("S05 source precision, units or support differs")
            np.testing.assert_array_equal(
                ds.corrected, original.counterfactual_historical_boundary
            )
            np.testing.assert_array_equal(ds.original, original.historical_advection)
            np.testing.assert_array_equal(ds.correction, ds.corrected - ds.original)
    diagnostics = output / "diagnostics/provenance.json"
    if diagnostics.exists():
        verify_records(
            diagnostics.parent, json.loads(diagnostics.read_text())["products"]
        )
    final = output / "provenance.json"
    if final.exists():
        verify_records(output, json.loads(final.read_text())["products"])
    return {
        "protected_original_files_unchanged": len(before),
        "corrected_months_each_hemisphere": 60,
        "completed_bounded_trajectories": pre["completed_bounded_trajectories"],
        "rejected_bounded_trajectories": len(pre["failures"]),
        "full_integrations_permitted": pre["three_day_principal_comparison_accepted"],
    }


def corrected_snapshot(grid, field, original_boundary, rate):
    """Independently check that only inflow traces and recipient RHS change."""
    tracer = np.asarray(field).ravel()[grid.active]
    if not np.isfinite(tracer).all():
        raise ValueError("Missing historical core tracer")
    boundary = historical_boundary(grid, field)
    old, old_q, _ = face_decomposition(grid, tracer, original_boundary)
    new, new_q, _ = face_decomposition(grid, tracer, boundary)
    np.testing.assert_array_equal(old_q[~grid.open], new_q[~grid.open])
    np.testing.assert_array_equal(
        old_q[grid.open][grid.outward >= 0], new_q[grid.open][grid.outward >= 0]
    )
    for key in ["shared", "open_outflow", "divergence_correction"]:
        np.testing.assert_array_equal(old[key], new[key])
    np.testing.assert_allclose(
        new["total"] - old["total"],
        new["open_inflow"] - old["open_inflow"],
        rtol=1e-12,
        atol=1e-18,
    )
    fields, residual = snapshot(grid, field, boundary, rate)
    if not np.isfinite(fields).all():
        raise ValueError("Incomplete corrected source support")
    np.testing.assert_allclose(fields[0], new["total"], rtol=1e-12, atol=1e-18)
    return fields[0], new["open_inflow"], residual


def prepare(root):
    """Verify all original evidence before writing independent corrected sources."""
    root = Path(root)
    output = root / DESTINATION
    before_path = output / "preservation_before.json"
    if output.exists() and {p.name for p in output.iterdir()} != {before_path.name}:
        raise FileExistsError("S05 source evidence exists; verify or resume preflight")
    print("Verifying all original scientific evidence", flush=True)
    verify_s04(root)
    before = (
        json.loads(before_path.read_text())
        if before_path.exists()
        else protected_records(root)
    )
    verify_records(root, before)
    context = load_context(root)
    output.mkdir(parents=True, exist_ok=True)
    if not before_path.exists():
        write_json(before_path, before)
    rows, local = [], []
    locations = list(csv.DictReader((root / S03 / "locations.csv").open()))
    checks = {}
    for h, item in context["hemispheres"].items():
        grid, data = item["grid"], item["data"]
        observed, _ = historical_grid(root, context, h)
        with xr.open_dataset(root / S03 / f"{h}_audit.nc") as ds:
            audit = ds.load()
        np.testing.assert_array_equal(audit.native_index, grid.active)
        np.testing.assert_array_equal(audit.month, BASELINE_MONTHS[1:].astype(str))
        np.testing.assert_array_equal(audit.time, item["baseline"].time.values[1:])
        np.testing.assert_array_equal(audit.H, data["H"].ravel()[grid.active])
        np.testing.assert_array_equal(audit.area, data["area"].ravel()[grid.active])
        np.testing.assert_array_equal(
            audit.paired_lambda, item["original"].paired_lambda
        )
        original = item["original"].historical_tendency.values[:, 0]
        corrected, inflow, residuals = [], [], []
        geometry = {
            key: getattr(grid, key).copy()
            for key in [
                "active",
                "volume",
                "flux",
                "divergence",
                "outward",
                "absolute_rate",
            ]
        }
        for i in range(1, 61):
            control = item["baseline"].control_boundary.values[i].ravel()
            g = 0.5 * (
                control[grid.native_left[grid.open]]
                + control[grid.native_right[grid.open]]
            )
            source, direct, residual = corrected_snapshot(
                grid, observed[i], g, item["original"].paired_lambda.values
            )
            np.testing.assert_allclose(
                source,
                audit.counterfactual_historical_boundary.values[i - 1],
                rtol=1e-12,
                atol=1e-18,
            )
            corrected.append(source)
            inflow.append(direct)
            residuals.append(residual)
        corrected, inflow = np.array(corrected), np.array(inflow)
        for key, value in geometry.items():
            np.testing.assert_array_equal(value, getattr(grid, key))
        checks[h] = {
            "months": 60,
            "core_cells": len(grid.active),
            "open_faces": int(grid.open.sum()),
            "missing_open_face_months": 0,
            "missing_corrected_source_cells": 0,
            "maximum_paired_identity_relative_residual": max(residuals),
            "maximum_saved_S03_difference_K_s": float(
                abs(corrected - audit.counterfactual_historical_boundary.values).max()
            ),
            "internal_and_outflow_traces": "exactly unchanged",
            "physical_geometry": "exactly unchanged",
        }
        stats = {
            key: source_statistics(value, duration_seconds())
            for key, value in [
                ("original", original),
                ("corrected", corrected),
                ("correction", corrected - original),
            ]
        }
        for scope, mask in [
            ("supported", np.ones(len(grid.active), bool)),
            ("interior", audit.interior.values == 1),
            ("boundary_influenced", audit.interior.values == 0),
        ]:
            for region in REGION_NAMES:
                use = mask & region_cells(
                    audit.latitude.values, audit.longitude.values, region
                )
                if not use.any():
                    continue
                area = audit.area.values[use]
                for name, fields in stats.items():
                    rows.append(
                        dict(
                            hemisphere=h,
                            scope=scope,
                            region=region,
                            source=name,
                            **{
                                k: float(weighted(v[use], area))
                                for k, v in fields.items()
                                if k
                                not in [
                                    "lag_one",
                                    "annual_and_longer_variance_fraction",
                                ]
                            },
                            spatial_minimum_K_s=float(fields["minimum"][use].min()),
                            spatial_maximum_K_s=float(fields["maximum"][use].max()),
                            direct_inflow_mean_K_s=float(
                                weighted(
                                    inflow[:, use],
                                    np.broadcast_to(area, inflow[:, use].shape),
                                )
                            )
                            if name == "corrected"
                            else None,
                        )
                    )
        for location in [v for v in locations if v["hemisphere"] == h]:
            j = int(np.flatnonzero(grid.active == int(location["native_index"]))[0])
            for i in range(60):
                local.append(
                    dict(
                        id=location["id"],
                        selection=location["selection"],
                        hemisphere=h,
                        month=str(BASELINE_MONTHS[i + 1]),
                        original_K_day=float(original[i, j] * 86400),
                        corrected_K_day=float(corrected[i, j] * 86400),
                        direct_inflow_K_day=float(inflow[i, j] * 86400),
                        original_cumulative_K=float(
                            np.sum(original[: i + 1, j] * duration_seconds()[: i + 1])
                        ),
                        corrected_cumulative_K=float(
                            np.sum(corrected[: i + 1, j] * duration_seconds()[: i + 1])
                        ),
                    )
                )
        result = xr.Dataset(
            {
                "original": (("time", "cell"), original),
                "corrected": (("time", "cell"), corrected),
                "correction": (("time", "cell"), corrected - original),
                "corrected_direct_inflow": (("time", "cell"), inflow),
                **{
                    f"{name}_{key}": ("cell", value)
                    for name, fields in stats.items()
                    for key, value in fields.items()
                },
                **{
                    key: audit[key] for key in ["H", "area", "interior", "native_index"]
                },
            },
            coords={
                key: audit[key]
                for key in ["time", "month", "cell", "latitude", "longitude"]
            },
            attrs={
                "boundary": "Historical average of both adjacent computational cells; original outflow and physical graph unchanged",
                "statistics": "Equal-month area weights; cumulative fields use actual seconds. Historical surface proxy, not fixed-layer observations.",
            },
        )
        for key in result.data_vars:
            if key in ["H", "area", "interior", "native_index"]:
                continue
            result[key].attrs["units"] = (
                "K"
                if "cumulative" in key
                else "1"
                if "lag_one" in key or "variance_fraction" in key
                else "K s-1"
            )
        result.to_netcdf(
            output / f"{h}_sources.nc",
            encoding={key: {"zlib": True, "complevel": 4} for key in result.data_vars},
        )
        print(
            f"{h}: all 60 corrected sources agree with S03; complete support",
            flush=True,
        )
    write_csv(output / "source_statistics.csv", rows)
    write_csv(output / "source_locations.csv", local)
    verify_records(root, before)
    write_json(
        output / "source_provenance.json",
        {
            "schema": "s05-source-v1",
            "checks": checks,
            "configuration_sha256": checksum(root / CONFIG),
            "code_sha256": code_records(root),
            "S03_provenance_sha256": checksum(root / S03 / "provenance.json"),
            "products": {p.name: checksum(p) for p in output.iterdir() if p.is_file()},
        },
    )
    return context


def settings(root, variant):
    matrix = tomllib.loads((Path(root) / CONFIG).read_text())["experiments"]
    entry = matrix[variant]
    if (
        entry
        != {
            "a": {"alpha": 1.0, "reference": "s02_a"},
            "b": {"alpha": 0.25, "reference": "s04_b"},
            "c": {"alpha": 0.5, "reference": "s04_c"},
        }[variant]
    ):
        raise ValueError("S05 matrix differs from approved weights/references")
    return {
        **blend_settings(root, alpha=entry["alpha"]),
        "mode": "s05",
        "name": f"S05-{variant.upper()} historical boundary consistency",
        "historical_boundary": "Average of adjacent historical computational cells; outflow unchanged",
        "matched_reference": entry["reference"],
    }


def difference_statistics(difference, area, mask):
    use = mask & np.isfinite(difference)
    if not use.any():
        return None
    d, w = np.abs(difference[use]), area[use]
    return {
        "rms_K": float(np.sqrt(np.average(d * d, weights=w))),
        "p95_K": float(percentile(d, w, [95])[0]),
        "p99_K": float(percentile(d, w, [99])[0]),
        "maximum_K": float(d.max()),
    }


def accepts(stats, criteria):
    return stats is not None and all(
        stats[key] <= criteria[key] for key in ["rms_K", "p99_K", "maximum_K"]
    )


def gradient_magnitude(field, data):
    """Use the existing S01/S04 strict stencil, excluding reduced polar caps."""
    from ssta_model.physics.ekman_mean_gradient import spherical_gradient

    ordinary = abs(data["latitude"]) != 90
    dx, dy = spherical_gradient(
        field[ordinary],
        data["latitude"][ordinary],
        data["longitude"],
        data["active"][ordinary],
    )
    result = np.full_like(field, np.nan)
    result[ordinary] = np.hypot(dx, dy)
    return result


def preflight(root, *, resume=False):
    """Two bounded two-month windows, both sources, three timesteps, three alphas.

    Original-source three-day trajectories are reused, not rerun. All policies
    start from the identical saved matched-reference state in each window.
    """
    root = Path(root)
    output = root / DESTINATION
    source_report = json.loads((output / "source_provenance.json").read_text())
    verify_records(output, source_report["products"])
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    config = tomllib.loads((root / CONFIG).read_text())["preflight"]
    if checksum(root / CONFIG) != source_report["configuration_sha256"]:
        raise ValueError("Preflight criteria changed after source preparation")
    if (output / "preflight.json").exists():
        raise FileExistsError("Completed preflight preserved; verify its decision")
    checkpoint = (
        json.loads((output / "preflight_checkpoint.json").read_text())
        if resume
        else None
    )
    failures = [] if checkpoint is None else checkpoint["failures"].copy()
    if resume:
        folder = output / checkpoint["directory"]
        verify_records(folder, checkpoint["products"])
    else:
        folder = output / "preflight"
        if folder.exists():
            if any(p.name != "definition.json" for p in folder.iterdir()):
                raise FileExistsError(
                    "Partial preflight contains products; diagnose before resuming"
                )
            # Retain the original failed setup definition; no integrations occurred.
            folder = output / "preflight_02"
        folder.mkdir(exist_ok=False)
    write_json(
        folder / ("resume_definition.json" if resume else "definition.json"),
        {
            "criteria": config,
            "code_sha256": code_records(root),
            "source_provenance_sha256": checksum(output / "source_provenance.json"),
            "starting_states": "Saved original-source matched experiment, identical for every source/policy within each window; not a corrected five-year trajectory",
        },
    )
    context = load_context(root)
    locations = list(csv.DictReader((root / S03 / "locations.csv").open()))
    comparisons, cell_rows, manifests = [], [], {}
    budgets_all = {}
    for variant in "abc":
        p = settings(root, variant)
        for h, item in context["hemispheres"].items():
            data, grid = item["data"], item["grid"]
            with xr.open_dataset(output / f"{h}_sources.nc") as ds:
                corrected = ds.corrected.values
                interior = ds.interior.values == 1
            with xr.open_dataset(
                root / f"runs/pinned_experiments/{p['matched_reference']}/model/{h}.nc"
            ) as ds:
                reference = ds.sst_anomaly.values
            masks = {"full_active": data["active"], "supported": data["core"]}
            core_interior = np.zeros(grid.shape, bool)
            core_interior.ravel()[grid.active] = interior
            masks.update(
                interior=core_interior,
                boundary_influenced=data["core"] & ~core_interior,
            )
            area = data["area"]
            for first in config["first_indices"]:
                window = str(BASELINE_MONTHS[first])
                initial = reference[first - 1].copy()
                gradient = gradient_magnitude(initial, data)
                use = data["core"] & np.isfinite(gradient)
                cutoff = percentile(gradient[use], area[use], [90])[0]
                scopes = {**masks, "frontal_top_decile": use & (gradient >= cutoff)}
                states = {"original_3.0": reference[first : first + 2]}
                for source in ["corrected", "original"]:
                    for days in config["coupling_days"]:
                        if source == "original" and days == 3:
                            continue
                        key = f"{variant}_{h}_{window}_{source}_{days}"
                        path = folder / f"{key}.nc"
                        if any(f["key"] == key for f in failures):
                            print("Retaining rejected interval", key, flush=True)
                            continue
                        if path.exists():
                            if (
                                checkpoint is None
                                or path.name not in checkpoint["products"]
                            ):
                                raise ValueError("Unverified partial preflight file")
                            with xr.open_dataset(path) as ds:
                                np.testing.assert_array_equal(
                                    ds.sst_anomaly.values[0], initial
                                )
                                np.testing.assert_array_equal(
                                    ds.time.values,
                                    (BASELINE_MONTHS[first - 1 : first + 2] + 1).astype(
                                        "datetime64[ns]"
                                    ),
                                )
                                if (
                                    json.loads(ds.attrs["parameters_json"]) != p
                                    or ds.attrs["source"] != source
                                    or ds.attrs["maximum_coupling_days"] != days
                                ):
                                    raise ValueError(
                                        "Preflight checkpoint definition differs"
                                    )
                                states[f"{source}_{days}"] = ds.sst_anomaly.values[1:]
                            budgets_all[key] = json.loads(
                                (folder / f"{key}_budgets.json").read_text()
                            )
                            manifests[path.name] = checksum(path)
                            print("Reusing verified interval", key, flush=True)
                            continue
                        print("Preflight", key, flush=True)
                        try:
                            state, budgets = integrate(
                                context,
                                p,
                                h,
                                days=days,
                                months=2,
                                first=first,
                                initial_state=initial,
                                historical_advection=corrected
                                if source == "corrected"
                                else None,
                            )
                        except RuntimeError as error:
                            failure = {
                                "key": key,
                                "error": str(error),
                                "status": "rejected; no valid trajectory returned; full integrations blocked",
                            }
                            write_json(folder / f"{key}_failure.json", failure)
                            failures.append(failure)
                            print("REJECTED", key, str(error), flush=True)
                            continue
                        states[f"{source}_{days}"] = state[1:]
                        ds = xr.Dataset(
                            {"sst_anomaly": (("time", "latitude", "longitude"), state)},
                            coords={
                                "time": (
                                    BASELINE_MONTHS[first - 1 : first + 2] + 1
                                ).astype("datetime64[ns]"),
                                "latitude": data["latitude"],
                                "longitude": data["longitude"],
                            },
                            attrs={
                                "source": source,
                                "maximum_coupling_days": days,
                                "parameters_json": json.dumps(p),
                                "initial_state": "Saved matched original-source reference",
                            },
                        )
                        ds.sst_anomaly.attrs["units"] = "K"
                        ds.to_netcdf(
                            path,
                            encoding={"sst_anomaly": {"zlib": True, "complevel": 4}},
                        )
                        manifests[path.name] = checksum(path)
                        budgets_all[key] = budgets
                        write_json(folder / f"{key}_budgets.json", budgets)
                for a, b, label in [
                    ("3.0", "1.0", "3_minus_1"),
                    ("1.0", "0.5", "1_minus_half"),
                    ("3.0", "0.5", "3_minus_half"),
                ]:
                    for source in ["corrected", "original"]:
                        if any(f"{source}_{day}" not in states for day in [a, b]):
                            continue
                        diff = states[f"{source}_{a}"] - states[f"{source}_{b}"]
                        for scope, mask in scopes.items():
                            # Both intermediate and final states, not endpoint only.
                            stats = difference_statistics(
                                diff.ravel(),
                                np.broadcast_to(area, diff.shape).ravel(),
                                np.broadcast_to(mask, diff.shape).ravel(),
                            )
                            comparisons.append(
                                dict(
                                    variant=variant,
                                    hemisphere=h,
                                    window=window,
                                    source=source,
                                    comparison=label,
                                    scope=scope,
                                    **stats,
                                )
                            )
                        for loc in [v for v in locations if v["hemisphere"] == h]:
                            cell_rows.append(
                                dict(
                                    variant=variant,
                                    hemisphere=h,
                                    window=window,
                                    source=source,
                                    comparison=label,
                                    id=loc["id"],
                                    maximum_K=float(
                                        abs(
                                            diff.reshape(2, -1)[
                                                :, int(loc["native_index"])
                                            ]
                                        ).max()
                                    ),
                                )
                            )
                        global_stats = comparisons[-len(scopes)]
                        print(
                            f"{variant} {h} {window} {source} {label}: RMS {global_stats['rms_K']:.6f} K; p99 {global_stats['p99_K']:.6f} K; max {global_stats['maximum_K']:.6f} K",
                            flush=True,
                        )
                if "corrected_0.5" not in states or "original_0.5" not in states:
                    continue
                effect = states["corrected_0.5"] - states["original_0.5"]
                numerical = (states["corrected_3.0"] - states["original_3.0"]) - effect
                for scope, mask in scopes.items():
                    for label, d in [
                        ("boundary_effect_half_day", effect),
                        ("boundary_effect_3_day_error_vs_half", numerical),
                    ]:
                        stats = difference_statistics(
                            d.ravel(),
                            np.broadcast_to(area, d.shape).ravel(),
                            np.broadcast_to(mask, d.shape).ravel(),
                        )
                        comparisons.append(
                            dict(
                                variant=variant,
                                hemisphere=h,
                                window=window,
                                source="matched_difference",
                                comparison=label,
                                scope=scope,
                                **stats,
                            )
                        )
    write_csv(output / "convergence_statistics.csv", comparisons)
    write_csv(output / "convergence_locations.csv", cell_rows)
    three = [
        r
        for r in comparisons
        if r["source"] == "corrected" and r["comparison"] == "3_minus_half"
    ]
    one = [
        r
        for r in comparisons
        if r["source"] == "corrected" and r["comparison"] == "1_minus_half"
    ]
    source_signal = []
    for row in comparisons:
        if row["comparison"] != "boundary_effect_3_day_error_vs_half":
            continue
        signal = next(
            s
            for s in comparisons
            if all(s[k] == row[k] for k in ["variant", "hemisphere", "window", "scope"])
            and s["comparison"] == "boundary_effect_half_day"
        )
        source_signal.append(
            {
                "variant": row["variant"],
                "hemisphere": row["hemisphere"],
                "window": row["window"],
                "scope": row["scope"],
                "maximum_error_K": row["maximum_K"],
                "maximum_signal_K": signal["maximum_K"],
                "passes": row["maximum_K"]
                <= config["signal_fraction"]
                * max(signal["maximum_K"], config["signal_floor_K"]),
            }
        )
    passed = (
        not failures
        and len(three) == 60
        and all(accepts(r, config) for r in three)
        and all(r["passes"] for r in source_signal)
    )
    result = {
        "directory": str(folder.relative_to(output)),
        "failures": failures,
        "completed_bounded_trajectories": len(budgets_all),
        "three_day_principal_comparison_accepted": passed,
        "one_day_vs_half_day_meets_absolute_criteria": not failures
        and len(one) == 60
        and all(accepts(r, config) for r in one),
        "criteria": config,
        "signal_checks": source_signal,
        "maximum_monthly_heat_relative_residual": max(
            b["whole_step_relative_budget"]
            for rows in budgets_all.values()
            for b in rows
        ),
        "maximum_prescribed_energy_relative_error": max(
            b["prescribed_advection_independent_relative_error"]
            for rows in budgets_all.values()
            for b in rows
        ),
        "products": {
            **manifests,
            **{p.name: checksum(p) for p in folder.glob("*.json")},
        },
        "decision": "proceed with matched three-day integrations"
        if passed
        else "STOP full integrations: local convergence or signal-separation criteria failed; refined matched original-source runs require a separate decision",
    }
    write_json(output / "preflight.json", result)
    print(
        json.dumps(
            {k: v for k, v in result.items() if k not in ["products", "signal_checks"]},
            indent=2,
        ),
        flush=True,
    )
    verify_records(root, json.loads((output / "preservation_before.json").read_text()))
    return result
