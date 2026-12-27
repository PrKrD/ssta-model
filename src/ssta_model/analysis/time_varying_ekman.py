"""Bounded transport/refinement validation and read-only two-year comparisons."""

import json
from pathlib import Path
from time import perf_counter

import numpy as np
import xarray as xr

from ssta_model.analysis.circulation import ekman_pumping
from ssta_model.analysis.obduction_sensitivity import metrics
from ssta_model.core.advection_acceleration import load_kernel
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.prepare import checksum
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.data.wind_stress import (
    EXTERNAL,
    diagnose_month,
    load_faces,
    monthly_faces,
    prepare_faces,
)
from ssta_model.forcing.historical import reconstruct_month
from ssta_model.interactive_preview import verify_result
from ssta_model.paths import resolve_path
from ssta_model.physics.masked_advection import MaskedMUSCL


def validate_physics(root):
    root = Path(root)
    target = root / "runs/time_varying_ekman_validation"
    path = target / "physics_validation.json"
    if path.exists():
        raise FileExistsError("Existing physical/refinement evidence preserved")
    started = perf_counter()
    cache, static, _ = prepare_cache(root)
    folder, wind = prepare_faces(root, cache, static["identity"])
    source = resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    before = checksum(source)
    kernel, engine = load_kernel(root / "runs/advection_kernel_cache")
    result = {
        "source_sha256": before,
        "wind_identity": wind["identity"],
        "hemispheres": {},
        "engine": engine,
    }
    for h in ["north", "south"]:
        data, geometry, _ = load_cached(cache, h)
        prepared = load_faces(folder, h)
        zeros = monthly_faces(prepared, np.zeros(12), data["east"], data["south"])
        for current, original in zip(zeros, [data["east"], data["south"]]):
            np.testing.assert_array_equal(current, original)
        zero = diagnose_month(root, h, np.zeros(12))
        with xr.open_dataset(source) as opened:
            mean = opened.sel(latitude=zero["latitude"]).load()
        use = abs(zero["latitude"]) >= 20
        for name in ["M_x", "M_y", "w_Ek"]:
            np.testing.assert_allclose(
                zero[name][use], mean[name].values[use], rtol=0, atol=0, equal_nan=True
            )
        np.testing.assert_allclose(
            zero["S_u_diagnostic_only"][use],
            mean.S_u.values[use],
            rtol=0,
            atol=0,
            equal_nan=True,
        )
        months = []
        for i in range(1, 24):
            east, south = monthly_faces(
                prepared, data["pcs"][i], data["east"], data["south"]
            )
            for field, original in [(east, data["east"]), (south, data["south"])]:
                np.testing.assert_array_equal(np.isfinite(field), np.isfinite(original))
            mask = np.isfinite(east) & np.isfinite(data["east"])
            delta = east[mask] - data["east"][mask]
            months.append(
                {
                    "month": str(np.datetime64("1979-01", "M") + i),
                    "east_face_anomaly_rms_m3_s": float(np.sqrt(np.mean(delta**2))),
                    "east_mean_face_rms_m3_s": float(
                        np.sqrt(np.mean(data["east"][mask] ** 2))
                    ),
                }
            )
        diagnostic = []
        for i in [1, 7]:
            actual = diagnose_month(root, h, data["pcs"][i])
            beta = []
            for component in ["eastward", "northward"]:
                with xr.open_dataset(
                    resolve_path(root, EXTERNAL) / f"{h}_{component}.nc"
                ) as fit:
                    beta.append(
                        reconstruct_month(
                            data["pcs"][i],
                            fit.coefficient.sel(latitude=mean.latitude).values,
                        )
                    )
            ax, ay, aw = ekman_pumping(
                *beta,
                mean.latitude.values,
                mean.longitude.values,
                ocean=mean.ocean.values == 1,
            )
            errors = {}
            roundoff_limits = {}
            for name, anomaly in [("M_x", ax), ("M_y", ay), ("w_Ek", aw)]:
                # Near-zero cancellation makes a purely relative criterion ill posed.
                # Bound absolute roundoff by 64 eps times the input field amplitude.
                bound = (
                    64
                    * np.finfo(float).eps
                    * max(
                        float(np.nanmax(abs(mean[name].values[use]))),
                        float(np.nanmax(abs(anomaly[use]))),
                    )
                )
                np.testing.assert_allclose(
                    actual[name][use],
                    (mean[name].values + anomaly)[use],
                    rtol=0,
                    atol=bound,
                    equal_nan=True,
                )
                roundoff_limits[name] = bound
                errors[name] = float(
                    np.nanmax(
                        abs(actual[name][use] - mean[name].values[use] - anomaly[use])
                    )
                )
            mask = (
                (mean.model_active.values == 1)
                & np.isfinite(mean.u_geo + mean.u_Ek)
                & np.isfinite(mean.v_geo + mean.v_Ek)
                & np.isfinite(ax)
                & np.isfinite(ay)
            )
            area = mean.model_cell_area.values[mask]
            speed_anomaly = np.hypot(ax[mask], ay[mask]) / mean.H.values[mask]
            diagnostic.append(
                {
                    "month": str(np.datetime64("1979-01", "M") + i),
                    "linearity_max_abs": errors,
                    "linearity_roundoff_bound": roundoff_limits,
                    "Ekman_anomaly_speed_rms_m_s": float(
                        np.sqrt(np.average(speed_anomaly**2, weights=area))
                    ),
                    "mean_Ekman_speed_rms_m_s": float(
                        np.sqrt(
                            np.average(
                                (
                                    mean.u_Ek.values[mask] ** 2
                                    + mean.v_Ek.values[mask] ** 2
                                ),
                                weights=area,
                            )
                        )
                    ),
                    "pumping_anomaly_rms_m_s": float(np.sqrt(np.nanmean(aw[use] ** 2))),
                    "diagnostic_Su_supported_cells": int(
                        np.isfinite(actual["S_u_diagnostic_only"][use]).sum()
                    ),
                }
            )
        forcing = reconstruct_month(data["pcs"][1], data["beta"])
        initial = data["initial"].copy()
        states = {}
        budgets = {}
        timings = {}
        for days in [7, 1]:
            clock = perf_counter()
            control, cinfo = advance_month(
                data,
                diffusion_stepper(geometry, data, 16.072239642825945, 1000),
                None,
                initial,
                forcing,
                "1979-02",
                16.072239642825945,
                max_days=days,
            )
            states[f"A{days}"] = control
            budgets[f"A{days}"] = cinfo
            for case in ["B", "C"]:
                east, south = (
                    (data["east"], data["south"])
                    if case == "B"
                    else monthly_faces(
                        prepared, data["pcs"][1], data["east"], data["south"]
                    )
                )
                grid = MaskedMUSCL(
                    data["area"] * data["H"],
                    data["core"],
                    east,
                    south,
                    kernel=kernel,
                    connectivity=data["connectivity"],
                )
                state, info = advance_month(
                    data,
                    diffusion_stepper(geometry, data, 16.072239642825945, 1000),
                    grid,
                    initial,
                    forcing,
                    "1979-02",
                    16.072239642825945,
                    initial,
                    control,
                    max_days=days,
                )
                states[case + str(days)] = state
                budgets[case + str(days)] = info
            timings[str(days)] = perf_counter() - clock
        result["hemispheres"][h] = {
            "zero_anomaly_bitwise_recovery": True,
            "all_months_face_support_identical": True,
            "monthly_transport": months,
            "native_diagnostic": diagnostic,
            "February_7_vs_1": {
                case: metrics(
                    states[case + "7"], states[case + "1"], data["area"], data["active"]
                )
                for case in ["A", "B", "C"]
            },
            "variable_minus_mean_response_refinement": metrics(
                states["C7"] - states["B7"],
                states["C1"] - states["B1"],
                data["area"],
                data["active"],
            ),
            "budgets": budgets,
            "seconds": timings,
            "supported_area_fraction": float(
                data["area"][data["core"]].sum() / data["area"][data["active"]].sum()
            ),
        }
    if checksum(source) != before:
        raise RuntimeError("Mean circulation changed")
    result["seconds"] = perf_counter() - started
    path.write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def compare_runs(root, mean_id, variable_id):
    root = Path(root)
    target = root / "runs/time_varying_ekman_validation"
    folder = root / "runs/interactive_damping"
    runs = {name: folder / id for name, id in [("B", mean_id), ("C", variable_id)]}
    if not all(verify_result(p) for p in runs.values()):
        raise ValueError("Run integrity failed")
    report = {"runs": {"B": mean_id, "C": variable_id}, "hemispheres": {}, "global": {}}
    all_values = {}
    weights = []
    masks = []
    summaries = {
        name: json.loads((path / "summary.json").read_text())
        for name, path in runs.items()
    }
    if summaries["B"]["control_identity"] != summaries["C"]["control_identity"]:
        raise ValueError("Control identities differ")
    cache, _, _ = prepare_cache(root)
    for h in ["north", "south"]:
        data, _, overlap = load_cached(cache, h)
        with (
            xr.open_dataset(runs["B"] / f"model/{h}.nc") as b,
            xr.open_dataset(runs["C"] / f"model/{h}.nc") as c,
        ):
            np.testing.assert_array_equal(b.control_boundary, c.control_boundary)
            np.testing.assert_array_equal(b.core, c.core)
            np.testing.assert_array_equal(
                b.sst_anomaly.values[0], c.sst_anomaly.values[0]
            )
            arrays = {
                "B": b.sst_anomaly.values.astype(float),
                "C": c.sst_anomaly.values.astype(float),
                "A": b.control.values.astype(float),
            }
        with xr.open_dataset(
            resolve_path(root, f"data/processed/{h}_era5_ssta.nc")
        ) as obs:
            # Native observations are aggregated with the same conservative coarse areas.
            from ssta_model.data.preview import aggregate

            area_native = None
            with xr.open_dataset(
                resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
            ) as source:
                lat = (
                    np.arange(90, 19.9, -0.25)
                    if h == "north"
                    else np.arange(-20, -90.1, -0.25)
                )
                native = source.sel(latitude=lat)
                area_native = native.model_cell_area.values
                active_native = native.model_active.values == 1
            arrays["ERA5"] = np.stack(
                [
                    aggregate(
                        obs.sst_anomaly.isel(time=i).values,
                        area_native,
                        data["native_mapping"],
                        data["active"].shape,
                        active_native,
                    )
                    for i in range(24)
                ]
            )
        active = np.broadcast_to(data["active"], arrays["B"][1:].shape)
        area = np.broadcast_to(data["area"], active.shape)
        pairs = {
            "C_minus_B": ("C", "B"),
            "B_minus_A": ("B", "A"),
            "C_minus_A": ("C", "A"),
            "A_vs_ERA5": ("A", "ERA5"),
            "B_vs_ERA5": ("B", "ERA5"),
            "C_vs_ERA5": ("C", "ERA5"),
        }
        report["hemispheres"][h] = {
            name: metrics(arrays[a][1:], arrays[b][1:], area, active)
            for name, (a, b) in pairs.items()
        }
        longitude = (data["longitude"] + 180) % 360 - 180
        report["hemispheres"][h]["regions"] = {}
        for name, mask in [
            ("core", data["core"]),
            (
                "Atlantic_sector",
                (longitude[None, :] >= -80) & (longitude[None, :] < 20),
            ),
            ("Indian_sector", (longitude[None, :] >= 20) & (longitude[None, :] < 120)),
            (
                "Pacific_sector",
                (longitude[None, :] >= 120) | (longitude[None, :] < -80),
            ),
        ]:
            report["hemispheres"][h]["regions"][name] = metrics(
                arrays["C"][1:], arrays["B"][1:], area, active & mask
            )
        report["hemispheres"][h]["monthly_spatial"] = monthly_spatial_metrics(
            arrays, data["area"], data["active"]
        )
        for name, array in arrays.items():
            all_values.setdefault(name, []).append(array[1:].reshape(23, -1))
        weights.append(data["area"].ravel())
        masks.append(data["active"].ravel())
    area = np.broadcast_to(np.concatenate(weights), (23, sum(len(w) for w in weights)))
    active = np.broadcast_to(np.concatenate(masks), area.shape)
    fields = {k: np.concatenate(v, axis=1) for k, v in all_values.items()}
    report["global"] = {
        name: metrics(fields[a], fields[b], area, active)
        for name, (a, b) in pairs.items()
    }
    report["global_monthly_spatial"] = monthly_spatial_metrics(
        fields,
        np.concatenate(weights),
        np.concatenate(masks),
        initialized=False,
    )
    report["runtime"] = {
        name: {
            k: s.get(k)
            for k in [
                "total_seconds",
                "peak_rss_bytes",
                "product_bytes",
                "matched_control_sources",
                "parameters",
            ]
        }
        for name, s in summaries.items()
    }
    report["budgets"] = {
        name: {
            "max_CFL": max(
                r["advection_max_inward_CFL"]
                for h in s["diagnostics"].values()
                for r in h["model"]
            ),
            "max_relative_month_budget": max(
                r["whole_step_relative_budget"]
                for h in s["diagnostics"].values()
                for r in h["model"]
            ),
            "max_advection_budget": max(
                r["advection_relative_budget_residual"]
                for h in s["diagnostics"].values()
                for r in h["model"]
            ),
        }
        for name, s in summaries.items()
    }
    (target / "sst_comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    return report


def monthly_spatial_metrics(fields, area, active, *, initialized=True):
    """Equal mean of 23 monthly spatial variances/correlations; exclude initialization."""
    from ssta_model.analysis.wind_stress_validation import pattern_correlation

    result = {}
    for name, values in fields.items():
        variance = []
        correlation = []
        for i in range(1 if initialized else 0, len(values)):
            mask = active & np.isfinite(values[i]) & np.isfinite(fields["ERA5"][i])
            v = values[i][mask]
            w = area[mask]
            mean = np.average(v, weights=w)
            variance.append(float(np.average((v - mean) ** 2, weights=w)))
            correlation.append(pattern_correlation(v, fields["ERA5"][i][mask], w))
        result[name] = {
            "mean_monthly_spatial_variance_K2": float(np.mean(variance)),
            "mean_monthly_pattern_correlation_ERA5": float(np.mean(correlation)),
            "monthly_spatial_variance_K2": variance,
        }
    return result
