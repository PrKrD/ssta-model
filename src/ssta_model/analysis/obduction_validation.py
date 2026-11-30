"""Read-only coefficient audit, bounded accuracy checks and matched SST diagnostics."""

import json
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.ndimage import distance_transform_edt

from ssta_model.analysis.circulation_sensitivity import interior, weighted_stats
from ssta_model.analysis.performance import statistics
from ssta_model.core.preview import advance_month, diffusion_stepper
from ssta_model.data.obduction import load_obduction, prepare_obduction
from ssta_model.data.preview_cache import load_cached, prepare_cache
from ssta_model.interactive import DEFAULT_GAMMA
from ssta_model.paths import resolve_path


def distribution(rate, gamma, area, active, support):
    weights = np.where(area > 0, area, 1.0)
    positive = support & (rate > 0)
    tau = np.full(rate.shape, np.nan)
    np.divide(1 / 86400, rate, out=tau, where=positive)
    total = float(area[support].sum())
    return {
        "active_cells": int(active.sum()),
        "active_area_m2": float(area[active].sum()),
        "supported": weighted_stats(rate, weights, support),
        "positive": weighted_stats(rate, weights, positive),
        "zero_cells": int((support & (rate == 0)).sum()),
        "zero_area_m2": float(area[support & (rate == 0)].sum()),
        "unsupported_cells": int((active & ~support).sum()),
        "unsupported_area_m2": float(area[active & ~support].sum()),
        "gamma": weighted_stats(gamma, weights, support),
        "timescale_days_positive": weighted_stats(tau, weights, positive),
        "area_exceeding_surface_gamma_fraction": float(
            area[support & (gamma > DEFAULT_GAMMA)].sum() / total
        ),
        "area_timescale_below_days_fraction": {
            str(days): float(area[positive & (tau < days)].sum() / total)
            for days in [4, 7, 14, 30, 365.25]
        },
    }


def isolated_accuracy():
    rows = []
    for tau in [4.0, 7.0, 30.0, 90.0, 365.25, 1e8]:
        for duration in [7.0, 28.0]:
            exact = np.exp(-duration / tau)
            row = {
                "timescale_days": tau,
                "duration_days": duration,
                "exact_remaining_fraction": float(exact),
            }
            for max_days in [7.0, 3.0]:
                n = int(np.ceil(duration / max_days))
                implicit = (1 + duration / n / tau) ** (-n)
                row[str(int(max_days))] = {
                    "pieces": n,
                    "remaining_fraction": implicit,
                    "absolute_error_per_unit_initial": implicit - exact,
                    "relative_remaining_error": implicit / exact - 1,
                }
            rows.append(row)
    return rows


def audit(root):
    root = Path(root).resolve()
    target = root / "runs/obduction_only_validation"
    target.mkdir(exist_ok=True)
    cache, static, _ = prepare_cache(root)
    obduction_cache, provenance = prepare_obduction(root, cache, static["identity"])
    results = {
        "provenance": provenance,
        "isolated_accuracy": isolated_accuracy(),
        "hemispheres": {},
    }
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as original:
        for hemisphere in ["north", "south"]:
            data, geometry, _ = load_cached(cache, hemisphere)
            obduction = load_obduction(obduction_cache, hemisphere)
            lat = (
                np.arange(90, 19.9, -0.25)
                if hemisphere == "north"
                else np.arange(-20, -90.1, -0.25)
            )
            source = original.sel(latitude=lat).load()
            active = source.model_active.values == 1
            support = active & (source.valid_S_u.values == 1)
            native = distribution(
                source.lambda_obd.values,
                source.gamma_obd.values,
                source.model_cell_area.values,
                active,
                support,
            )
            coarse = distribution(
                obduction["obduction_lambda"],
                obduction["obduction_gamma"],
                data["area"],
                data["active"],
                obduction["obduction_supported"],
            )
            # Source-grid diagnostics only; unsupported derivatives stay NaN.
            h = source.H.values
            phi = np.deg2rad(lat)
            dx = (np.roll(h, -1, axis=1) - np.roll(h, 1, axis=1)) / (
                2 * 6371000 * np.deg2rad(0.25) * np.cos(phi[:, None])
            )
            dy = np.gradient(h, phi, axis=0) / 6371000
            gradient = np.hypot(dx, dy)
            valid_ocean = (source.valid_geo_vector.values == 1) | (
                source.ocean.values != 1
            )
            distance = distance_transform_edt(np.tile(valid_ocean, (1, 3)))[
                :, 1440:2880
            ]
            rate = obduction["obduction_lambda"]
            hotspots = []
            for flat in np.argsort(np.where(np.isfinite(rate), rate, -np.inf).ravel())[
                -10:
            ][::-1]:
                y, x = np.unravel_index(flat, rate.shape)
                children = data["native_mapping"] == flat
                finite = children & np.isfinite(gradient)
                hotspots.append(
                    {
                        "latitude": float(data["latitude"][y]),
                        "longitude": float(data["longitude"][x]),
                        "lambda_s_1": float(rate[y, x]),
                        "gamma_W_m2_K": float(obduction["obduction_gamma"][y, x]),
                        "timescale_days": float(1 / rate[y, x] / 86400),
                        "max_native_H_slope_m_per_km": float(
                            gradient[finite].max() * 1000
                        )
                        if finite.any()
                        else None,
                        "nearest_missing_ocean_velocity_cells": float(
                            distance[children].min()
                        ),
                    }
                )
            applied = np.where(obduction["obduction_supported"], rate, 0.0)
            forcing = np.einsum("k,kij->ij", data["pcs"][1], data["beta"])
            seven, seven_budget = advance_month(
                data,
                diffusion_stepper(geometry, data, DEFAULT_GAMMA, 1000.0, applied),
                None,
                data["initial"],
                forcing,
                "1979-02",
                DEFAULT_GAMMA,
            )
            three, three_budget = advance_month(
                data,
                diffusion_stepper(geometry, data, DEFAULT_GAMMA, 1000.0, applied),
                None,
                data["initial"],
                forcing,
                "1979-02",
                DEFAULT_GAMMA,
                max_days=3,
            )
            groups = {
                "active": data["active"],
                "supported": obduction["obduction_supported"],
                "strong": obduction["obduction_supported"]
                & (obduction["obduction_gamma"] > DEFAULT_GAMMA),
                "interior": interior(obduction["obduction_supported"], 4),
            }
            sensitivity = {
                name: statistics(seven, three, data["area"], mask)
                for name, mask in groups.items()
                if mask.any()
            }
            results["hemispheres"][hemisphere] = {
                "native": native,
                "coarse": coarse,
                "hotspots": hotspots,
                "february_7_vs_3_days": sensitivity,
                "seven_day_budget": seven_budget,
                "three_day_budget": three_budget,
            }
            print(
                hemisphere,
                "support km2",
                coarse["supported"]["area_m2"] / 1e6,
                "tau days",
                coarse["timescale_days_positive"]["min"],
                "7vs3 RMSE",
                sensitivity["active"]["rmse_K"],
                flush=True,
            )
    results["decision"] = (
        "Proceed only as an exploratory seven-day obduction-only sensitivity; hotspot decay is temporally under-resolved, coefficients are not physically validated. No clipping or parameter tuning."
    )
    (target / "coefficient_audit.json").write_text(json.dumps(results, indent=2))
    return results


def compare_run(root, run_id):
    """Paired monthly diagnostics only; never integrates or changes run products."""
    root = Path(root).resolve()
    folder = root / "runs/interactive_damping" / run_id
    target = root / "runs/obduction_only_validation"
    summary = json.loads((folder / "summary.json").read_text())
    cache, static, _ = prepare_cache(root)
    results = {
        "run_id": run_id,
        "hemispheres": {},
        "summary": summary,
        "statistics": "Area weighted; equal weighting of 23 integrated months; January excluded. ERA5 monthly means compared with same-month model interval-end states.",
    }
    figures = {}
    with xr.open_dataset(
        resolve_path(root, "data/processed/mean_circulation_era5_1979_2025.nc")
    ) as circulation:
        for hemisphere in ["north", "south"]:
            data, _, _ = load_cached(cache, hemisphere)
            with xr.open_dataset(folder / "model" / f"{hemisphere}.nc") as ds:
                model = ds.sst_anomaly.values.astype(float)
                control = ds.control.values.astype(float)
                support = ds.obduction_supported.values == 1
                gamma = ds.obduction_gamma.values
                np.testing.assert_array_equal(model[0], control[0])
                source = summary["matched_control_sources"][hemisphere]
                if source:
                    with xr.open_dataset(
                        root
                        / "runs/interactive_damping"
                        / source["run_id"]
                        / "model"
                        / f"{hemisphere}.nc"
                    ) as old:
                        np.testing.assert_array_equal(control, old.control.values)
            latitude = (
                np.arange(90, 19.9, -0.25)
                if hemisphere == "north"
                else np.arange(-20, -90.1, -0.25)
            )
            native = (
                circulation[["model_active", "model_cell_area"]]
                .sel(latitude=latitude)
                .load()
            )
            native_active = native.model_active.values == 1
            era = []
            from ssta_model.data.preview import aggregate

            with xr.open_dataset(
                resolve_path(root, f"data/processed/{hemisphere}_era5_ssta.nc")
            ) as observations:
                for i in range(24):
                    era.append(
                        aggregate(
                            observations.sst_anomaly.isel(time=i).values,
                            native.model_cell_area.values,
                            data["native_mapping"],
                            data["H"].shape,
                            native_active,
                        )
                    )
            era = np.stack(era)
            distance = distance_transform_edt(
                np.tile(support | ~data["active"], (1, 3))
            )[:, support.shape[1] : 2 * support.shape[1]]
            longitude = (data["longitude"] + 180) % 360 - 180
            masks = {
                "active": data["active"],
                "supported": support,
                "interior": interior(support, 4),
                "unsupported": data["active"] & ~support,
                "zero_coefficient": support & (gamma == 0),
                "strong": support & (gamma > DEFAULT_GAMMA),
                "weak_positive": support & (gamma > 0) & (gamma <= DEFAULT_GAMMA),
                "near_support_boundary": support & (distance <= 2),
            }
            masks["atlantic_30_60"] = (
                data["active"]
                & (abs(data["latitude"][:, None]) >= 30)
                & (abs(data["latitude"][:, None]) <= 60)
                & (longitude[None, :] >= -80)
                & (longitude[None, :] <= 0)
            )
            if hemisphere == "north":
                masks["kuroshio"] = (
                    data["active"]
                    & (data["latitude"][:, None] >= 30)
                    & (data["latitude"][:, None] <= 50)
                    & (longitude[None, :] >= 130)
                )
            else:
                masks["southern_ocean"] = (
                    data["active"]
                    & (data["latitude"][:, None] >= -60)
                    & (data["latitude"][:, None] <= -40)
                )
            groups = {}
            for name, mask in masks.items():
                if not mask.any():
                    continue
                rows = []
                weights = data["area"][mask]
                weights = weights / weights.sum()
                for i in range(1, 24):
                    a = statistics(model[i], era[i], data["area"], mask)
                    b = statistics(control[i], era[i], data["area"], mask)
                    response = statistics(model[i], control[i], data["area"], mask)
                    rows.append(
                        {
                            "month": str(np.datetime64("1979-01", "M") + i),
                            "model_vs_era5": a,
                            "control_vs_era5": b,
                            "response": response,
                            "model_positive_amplitude_K": float(
                                np.sum(weights * np.maximum(model[i][mask], 0))
                            ),
                            "control_positive_amplitude_K": float(
                                np.sum(weights * np.maximum(control[i][mask], 0))
                            ),
                            "model_negative_amplitude_K": float(
                                np.sum(weights * np.maximum(-model[i][mask], 0))
                            ),
                            "control_negative_amplitude_K": float(
                                np.sum(weights * np.maximum(-control[i][mask], 0))
                            ),
                        }
                    )
                groups[name] = {
                    "area_m2": float(data["area"][mask].sum()),
                    "cells": int(mask.sum()),
                    "months": rows,
                    "response_rms_K": float(
                        np.sqrt(np.mean([r["response"]["rmse_K"] ** 2 for r in rows]))
                    ),
                    "model_era5_rms_K": float(
                        np.sqrt(
                            np.mean([r["model_vs_era5"]["rmse_K"] ** 2 for r in rows])
                        )
                    ),
                    "control_era5_rms_K": float(
                        np.sqrt(
                            np.mean([r["control_vs_era5"]["rmse_K"] ** 2 for r in rows])
                        )
                    ),
                    "mean_model_era5_spatial_correlation": float(
                        np.mean([r["model_vs_era5"]["correlation"] for r in rows])
                    ),
                    "mean_control_era5_spatial_correlation": float(
                        np.mean([r["control_vs_era5"]["correlation"] for r in rows])
                    ),
                    "mean_model_variance_K2": float(
                        np.mean([r["model_vs_era5"]["variance_K2"] for r in rows])
                    ),
                    "mean_control_variance_K2": float(
                        np.mean([r["control_vs_era5"]["variance_K2"] for r in rows])
                    ),
                }
                for key in [
                    "model_positive_amplitude_K",
                    "control_positive_amplitude_K",
                    "model_negative_amplitude_K",
                    "control_negative_amplitude_K",
                ]:
                    groups[name][key] = float(np.mean([r[key] for r in rows]))
            budgets = summary["diagnostics"][hemisphere]["model"]
            assert all(r["advection_substeps"] == 0 for r in budgets)
            results["hemispheres"][hemisphere] = {
                "groups": groups,
                "heat_J": {
                    name: sum(r[name] for r in budgets)
                    for name in [
                        "atmospheric_forcing_J",
                        "air_sea_damping_J",
                        "horizontal_diffusion_J",
                        "obduction_damping_J",
                        "heat_content_change_J",
                        "heat_budget_residual_J",
                        "obduction_warm_anomaly_removal_J",
                        "obduction_cold_anomaly_relaxation_J",
                    ]
                },
                "maximum_relative_budget": max(
                    r["whole_step_relative_budget"] for r in budgets
                ),
                "maximum_solver_residual_W_m2": max(
                    r["maximum_budget_residual_w_m2"] for r in budgets
                ),
            }
            figures[hemisphere] = {
                "data": data,
                "model": model[-1],
                "control": control[-1],
                "support": support,
                "gamma": gamma,
                "classification": np.where(
                    ~data["active"],
                    np.nan,
                    np.where(~support, 0, np.where(gamma == 0, 1, 2)),
                ),
            }
            print(
                hemisphere,
                {k: v for k, v in groups["active"].items() if k not in ["months"]},
                flush=True,
            )
    results["disk_bytes"] = sum(
        p.stat().st_size for p in folder.rglob("*") if p.is_file()
    )
    (target / "comparison.json").write_text(json.dumps(results, indent=2))
    plot_run(figures, target)
    return results


def plot_run(fields, target):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, SymLogNorm

    def plot(ax, data, value, **kwargs):
        lon = (data["longitude"] + 180) % 360 - 180
        order = np.argsort(lon)
        x = np.r_[lon[order] - 0.25, lon[order][-1] + 0.25, lon[order][-1] + 0.75]
        latitude = (
            np.arange(90, 19.9, -0.25)
            if data["latitude"][0] > 0
            else np.arange(-20, -90.1, -0.25)
        )
        groups = data["native_mapping"][:, 0] // len(lon)
        y = np.r_[
            min(90, latitude[0] + 0.125),
            [
                max(-90, latitude[np.flatnonzero(groups == i)[-1]] - 0.125)
                for i in range(len(data["latitude"]))
            ],
        ]
        field = value[:, order]
        field = np.c_[field, field[:, :1]]
        handle = ax.pcolormesh(x, y, field, shading="flat", rasterized=True, **kwargs)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90 if latitude[0] < 0 else 20, -20 if latitude[0] < 0 else 90)
        ax.set_xlabel("Longitude (°E)")
        ax.set_ylabel("Latitude (°N)")
        return handle

    fig, axes = plt.subplots(2, 2, figsize=(13, 7), constrained_layout=True)
    for row, (hemisphere, entry) in enumerate(fields.items()):
        a = plot(
            axes[row, 0],
            entry["data"],
            entry["gamma"],
            cmap="magma",
            norm=SymLogNorm(
                linthresh=1,
                vmin=0,
                vmax=max(np.nanmax(e["gamma"]) for e in fields.values()),
            ),
        )
        fig.colorbar(
            a, ax=axes[row, 0], label="Equivalent obduction γ (W m⁻² K⁻¹), log above 1"
        )
        b = plot(
            axes[row, 1],
            entry["data"],
            entry["classification"],
            cmap=ListedColormap(["#999999", "#4c78a8", "#f58518"]),
            vmin=-0.5,
            vmax=2.5,
        )
        bar = fig.colorbar(b, ax=axes[row, 1], ticks=[0, 1, 2])
        bar.ax.set_yticklabels(["Unsupported", "Supported zero", "Positive obduction"])
        axes[row, 0].set_title(f"{hemisphere}: unmodified strict-support coefficient")
        axes[row, 1].set_title(f"{hemisphere}: support classes; land omitted")
    fig.savefig(target / "coefficient_support.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(16, 7), constrained_layout=True)
    limit = max(
        np.nanpercentile(abs(e[k]), 98)
        for e in fields.values()
        for k in ["model", "control"]
    )
    response_limit = max(
        np.nanpercentile(abs(e["model"] - e["control"]), 98) for e in fields.values()
    )
    for row, (hemisphere, e) in enumerate(fields.items()):
        for col, (name, value, bound) in enumerate(
            [
                ("Control", e["control"], limit),
                ("Obduction only", e["model"], limit),
                ("Obduction minus control", e["model"] - e["control"], response_limit),
            ]
        ):
            handle = plot(
                axes[row, col], e["data"], value, cmap="RdBu_r", vmin=-bound, vmax=bound
            )
            axes[row, col].set_title(f"{hemisphere}: {name}, December 1980")
            fig.colorbar(
                handle, ax=axes[row, col], label="SST anomaly (K)", extend="both"
            )
    fig.savefig(target / "december_sst_response.png", dpi=150)
    plt.close(fig)
