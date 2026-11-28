"""Coverage, physical interpretation and figures for an offline circulation candidate."""

import json
import tomllib
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

from ssta_model.analysis.circulation import RADIUS
from ssta_model.analysis.eof_wind_stress import statistics


def summary(a, mask=None):
    a = np.asarray(a)
    valid = np.isfinite(a)
    if mask is not None:
        valid &= mask
    v = a[valid]
    if not v.size:
        return {"finite": 0}
    return {
        "finite": int(v.size),
        "min": float(v.min()),
        "max": float(v.max()),
        "mean": float(v.mean()),
        "rms": float(np.sqrt(np.mean(v * v))),
        "percentiles": {
            str(p): float(np.percentile(v, p)) for p in [1, 5, 25, 50, 75, 95, 99]
        },
    }


def diagnose(ds, output, config):
    active = ds.model_active.values == 1
    ocean = ds.ocean.values == 1
    area = ds.model_cell_area.values
    lat, lon = ds.latitude.values, ds.longitude.values
    regions = {
        "global": active,
        "north": active & (lat[:, None] >= 20),
        "south": active & (lat[:, None] <= -20),
    }
    report = {"coverage": {}, "statistics": {}, "extremes": {}}
    for region, use in regions.items():
        whole = float(area[use].sum())
        report["coverage"][region] = {
            "active_cells": int(use.sum()),
            "active_area_m2": whole,
        }
        for key in [
            "valid_geo_east",
            "valid_geo_north",
            "valid_geo_vector",
            "valid_Ekman_transport",
            "valid_Ekman_pumping",
            "valid_S_geo",
            "circulation_valid",
        ]:
            valid = use & (ds[key].values == 1)
            report["coverage"][region][key] = {
                "cells": int(valid.sum()),
                "area_m2": float(area[valid].sum()),
                "fraction_active_area": float(area[valid].sum() / whole),
            }
    for key in [
        "tau_x",
        "tau_y",
        "M_x",
        "M_y",
        "u_geo",
        "v_geo",
        "u_Ek",
        "v_Ek",
        "w_Ek",
        "S_geo",
        "S_u",
        "lambda_obd",
        "gamma_obd",
        "obduction_timescale_days",
        "obduction_timescale_years",
    ]:
        report["statistics"][key] = summary(ds[key].values, active)
    su = ds.S_u.values
    lam = ds.lambda_obd.values
    valid = np.isfinite(su)
    area_valid = float(area[valid].sum())
    report["signed_area_fractions"] = {
        name: float(area[valid & condition].sum() / area_valid)
        for name, condition in [
            ("subduction", su > 0),
            ("obduction", su < 0),
            ("zero", su == 0),
        ]
    }
    with Path(config["surface_damping"]["configuration"]).open("rb") as f:
        gamma = tomllib.load(f)["surface_damping"]["gamma_w_m2_k"]
    report["comparison_surface_damping"] = {
        "gamma_W_m2_K": gamma,
        "obduction_stronger_fraction_valid_area": float(
            area[valid & (ds.gamma_obd.values > gamma)].sum() / area_valid
        ),
        "ratio_gamma_obd_to_surface": summary(ds.gamma_obd.values / gamma, valid),
        "surface_damping_timescale_days": summary(
            1025 * 3990 * ds.H.values / gamma / 86400, active
        ),
    }
    report["short_timescale_valid_area_fractions"] = {
        str(days): float(
            area[valid & (ds.obduction_timescale_days.values < days)].sum() / area_valid
        )
        for days in [1, 7, 30, 365.25]
    }
    h = ds.H.values
    phi = np.deg2rad(lat)
    gx = (np.roll(h, -1, 1) - np.roll(h, 1, 1)) / (
        2 * np.deg2rad(0.25) * RADIUS * np.cos(phi[:, None])
    )
    gy = np.gradient(h, phi, axis=0) / RADIUS
    slope = np.hypot(gx, gy)
    # Periodic tiled grid for distance to physical land / missing vector support.
    distance = {}
    for name, mask in [
        ("land", ocean),
        ("velocity_gap", ds.valid_geo_vector.values == 1),
    ]:
        distance[name] = distance_transform_edt(np.tile(mask, (1, 3)))[
            :, lon.size : 2 * lon.size
        ]
    for key in ["S_geo", "S_u", "lambda_obd"]:
        a = ds[key].values
        rank = np.argsort(np.where(active & np.isfinite(a), abs(a), -np.inf).ravel())[
            -12:
        ][::-1]
        records = []
        for flat in rank:
            i, j = np.unravel_index(flat, a.shape)
            records.append(
                {
                    "latitude": float(lat[i]),
                    "longitude": float(lon[j]),
                    "value": float(a[i, j]),
                    "H_m": float(h[i, j]),
                    "u_m_s": float(ds.u_geo.values[i, j]),
                    "v_m_s": float(ds.v_geo.values[i, j]),
                    "H_slope_m_per_m": float(slope[i, j])
                    if np.isfinite(slope[i, j])
                    else None,
                    "distance_to_land_grid_cells": float(distance["land"][i, j]),
                    "distance_to_velocity_gap_grid_cells": float(
                        distance["velocity_gap"][i, j]
                    ),
                    "obduction_days": float(ds.obduction_timescale_days.values[i, j])
                    if lam[i, j] > 0
                    else None,
                }
            )
        report["extremes"][key] = records
    old = Path("runs/circulation_reconstruction/subduction.npz")
    if old.exists():
        with np.load(old) as previous:
            yi = np.rint((90 - previous["latitude"]) * 4).astype(int)
            xi = np.rint((previous["longitude"] % 360) * 4).astype(int)
            report["previous_0_5_degree_comparison"] = {
                current: statistics(
                    ds[current].values[np.ix_(yi, xi)],
                    previous[prior],
                    np.ones(previous[prior].shape, dtype=bool),
                )
                for current, prior in [
                    ("S_geo", "S_fv"),
                    ("w_Ek", "w_Ek"),
                    ("S_u", "total"),
                ]
            }
    report["numerical_validation"] = {
        "missing_lambda_matches_total": bool(
            np.array_equal(np.isfinite(lam), np.isfinite(su) & np.isfinite(h) & (h > 0))
        ),
        "nonnegative_lambda": bool(np.all(lam[np.isfinite(lam)] >= 0)),
        "zero_damping_at_positive_subduction": bool(np.all(lam[su >= 0] == 0)),
        "total_identity_max_abs": float(
            np.nanmax(abs(su - (ds.S_geo.values - ds.w_Ek.values)))
        ),
        "no_finite_timescale_at_zero_lambda": bool(
            np.isnan(ds.obduction_timescale_days.values[lam == 0]).all()
        ),
        "no_activation": bool(np.all(~np.isfinite(su) | active)),
    }
    if not all(
        v if isinstance(v, bool) else v == 0
        for v in report["numerical_validation"].values()
    ):
        raise ValueError("Derived-field validation failed")
    (output / "diagnostics.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    plot_fields(ds, output)
    return report


def plot_fields(ds, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for filename, fields in [
        (
            "circulation_fields.png",
            [
                ("u_geo", 0.3, 1),
                ("v_geo", 0.3, 1),
                ("w_Ek", 150, 31557600),
                ("S_geo", 2000, 31557600),
                ("S_u", 2000, 31557600),
                ("gamma_obd", 100, 1),
            ],
        ),
        (
            "coverage_and_damping.png",
            [
                ("valid_geo_vector", 1, 1),
                ("circulation_valid", 1, 1),
                ("obduction_timescale_days", 365, 1),
                ("lambda_obd", 1e-6, 1),
            ],
        ),
    ]:
        fig, axes = plt.subplots(
            len(fields) // 2,
            2,
            figsize=(13, 3.4 * (len(fields) // 2)),
            constrained_layout=True,
        )
        for ax, (key, limit, multiplier) in zip(axes.ravel(), fields, strict=True):
            a = ds[key].values * multiplier
            signed = key in ["u_geo", "v_geo", "w_Ek", "S_geo", "S_u"]
            ax.set_facecolor("#dddddd")
            image = ax.pcolormesh(
                ds.longitude,
                ds.latitude,
                a,
                shading="nearest",
                cmap="RdBu_r" if signed else "viridis",
                vmin=-limit if signed else 0,
                vmax=limit,
                rasterized=True,
            )
            ax.set(title=key, xlabel="Longitude (°E)", ylabel="Latitude (°N)")
            units = "m yr⁻¹" if multiplier == 31557600 else ds[key].attrs["units"]
            fig.colorbar(image, ax=ax, shrink=0.7, label=units)
        fig.suptitle(
            "Offline circulation candidate: missing values grey; display saturation does not clip data"
        )
        fig.savefig(output / filename, dpi=150)
        plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    for ax, key in zip(
        axes, ["S_u", "lambda_obd", "obduction_timescale_days"], strict=True
    ):
        a = ds[key].values
        values = a[np.isfinite(a)]
        if key == "S_u":
            values = values * 31557600
            ax.hist(values, bins=100)
            ax.set_yscale("log")
            ax.set_xlabel("S_u (m yr⁻¹)")
        else:
            values = values[values > 0]
            ax.hist(np.log10(values), bins=80)
            ax.set_xlabel(f"log10 {key} ({ds[key].attrs['units']})")
        ax.set_ylabel("Finite cells (unweighted)")
        ax.set_title(key)
    fig.savefig(output / "histograms.png", dpi=150)
    plt.close(fig)
